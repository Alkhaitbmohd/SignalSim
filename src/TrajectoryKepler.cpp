//----------------------------------------------------------------------
// TrajectoryKepler.cpp:
//   Closed-form two-body Keplerian propagator for CTrajectorySegment.
//   No perturbations (J2/drag/SRP deferred to Stage 8 Part 1.12b).
//
//   Frame convention: ECI and ECEF coincide at trajectory t=0. This
//   matches SignalSim's existing GLONASS CIS->CTS handling
//   (src/Coordinate.cpp::CisToCts) and the convention IFdataGen
//   already expects from every other segment type. It is *not* true
//   J2000 ECI; SP3/SGP4 ingest would require GMST/IERS handling that
//   is out of scope for 1.12a.
//
//   References:
//     Vallado, "Fundamentals of Astrodynamics and Applications" 4ed,
//       Ch. 1 (two-body) and Ch. 3 (coordinate systems).
//     Curtis, "Orbital Mechanics for Engineering Students" 3ed, Ch. 4
//       (perifocal-to-ECI 3-1-3 rotation).
//
//----------------------------------------------------------------------

#include <math.h>

#include "ConstVal.h"
#include "Trajectory.h"
#include "MessageOutput.h"

// Newton-Raphson solver for Kepler's equation M = E - e*sin(E).
// 8-iteration cap; LEO eccentricities (e <~ 0.01) converge in 3-4 to
// double precision. Tolerance 1e-12 rad.
static double SolveKepler(double M, double e)
{
	double E = M;
	for (int k = 0; k < 8; k++)
	{
		double f = E - e * sin(E) - M;
		double fp = 1.0 - e * cos(E);
		double dE = f / fp;
		E -= dE;
		if (fabs(dE) < 1e-12) break;
	}
	return E;
}

// Compute ECI position+velocity from elements at a given time-since-element-epoch.
// Stored in r[3] and v[3].
static void KeplerToEci(const KeplerElements &el, double t, double *r_eci, double *v_eci)
{
	const double mu = WGS_SQRT_GM * WGS_SQRT_GM;

	// Mean motion + mean anomaly at t
	double n = sqrt(mu / (el.a * el.a * el.a));
	double E0 = atan2(sqrt(1.0 - el.e * el.e) * sin(el.nu0), el.e + cos(el.nu0));
	double M0 = E0 - el.e * sin(E0);
	double M = M0 + n * t;
	double E = SolveKepler(M, el.e);

	// Eccentric -> true anomaly + radius
	double nu = 2.0 * atan2(sqrt(1.0 + el.e) * sin(0.5 * E),
	                        sqrt(1.0 - el.e) * cos(0.5 * E));
	double r = el.a * (1.0 - el.e * cos(E));

	// Position in perifocal (PQW) frame
	double cnu = cos(nu), snu = sin(nu);
	double x_p = r * cnu;
	double y_p = r * snu;

	// Velocity in perifocal frame (Curtis eq. 4.62)
	double p = el.a * (1.0 - el.e * el.e);
	double sqrt_mu_p = sqrt(mu / p);
	double vx_p = -sqrt_mu_p * snu;
	double vy_p =  sqrt_mu_p * (el.e + cnu);

	// Perifocal -> ECI via 3-1-3 (Omega, i, omega) Euler rotation.
	// Matrix elements per Curtis Algorithm 4.5 / Vallado eq 3-21.
	double cR = cos(el.Omega), sR = sin(el.Omega);
	double ci = cos(el.i),     si = sin(el.i);
	double cw = cos(el.omega), sw = sin(el.omega);
	double R11 = cR * cw - sR * sw * ci;
	double R12 = -cR * sw - sR * cw * ci;
	double R21 = sR * cw + cR * sw * ci;
	double R22 = -sR * sw + cR * cw * ci;
	double R31 = sw * si;
	double R32 = cw * si;
	// Third column unused: x_p,y_p have z_p = 0 in perifocal.

	r_eci[0] = R11 * x_p + R12 * y_p;
	r_eci[1] = R21 * x_p + R22 * y_p;
	r_eci[2] = R31 * x_p + R32 * y_p;
	v_eci[0] = R11 * vx_p + R12 * vy_p;
	v_eci[1] = R21 * vx_p + R22 * vy_p;
	v_eci[2] = R31 * vx_p + R32 * vy_p;
}

// ECI -> ECEF z-axis rotation by theta = omega_E * t.
// ECEF rotates eastward relative to ECI, so r_ECEF = R_z(-theta) r_ECI:
//   x_ECEF =  cos_th * x_ECI + sin_th * y_ECI
//   y_ECEF = -sin_th * x_ECI + cos_th * y_ECI
//   z_ECEF =  z_ECI
// Velocity transform: v_ECEF = R_z(-theta) * (v_ECI - omega_E_vec x r_ECI),
// because the time derivative of the rotation contributes a -omega x r term.
static void EciToEcef(double t, const double *r_eci, const double *v_eci,
                      KINEMATIC_INFO &PosVel)
{
	double theta = WGS_OMEGDOTE * t;
	double cth = cos(theta), sth = sin(theta);

	PosVel.x =  cth * r_eci[0] + sth * r_eci[1];
	PosVel.y = -sth * r_eci[0] + cth * r_eci[1];
	PosVel.z =  r_eci[2];

	// v_inertial_relative = v_eci - omega_E x r_eci, then rotate.
	double omega = WGS_OMEGDOTE;
	double vrel_x = v_eci[0] - (-omega * r_eci[1]);  // omega_E x r = (0,0,omega) x (rx,ry,rz) = (-omega*ry, omega*rx, 0)
	double vrel_y = v_eci[1] - ( omega * r_eci[0]);
	double vrel_z = v_eci[2];

	PosVel.vx =  cth * vrel_x + sth * vrel_y;
	PosVel.vy = -sth * vrel_x + cth * vrel_y;
	PosVel.vz =  vrel_z;
}

int CTrajectoryKepler::SetSegmentParam(CTrajectorySegment *PrevSegment,
                                       TrajectoryDataType /*DataType1*/, double /*Data1*/,
                                       TrajectoryDataType /*DataType2*/, double /*Data2*/)
{
	// Stage 8 Part 1.12a: single-segment Kepler trajectories only.
	// Chaining a Kepler segment after another segment would require the prior
	// state to define the orbit, but the orbit is already specified by
	// m_Elements — there is no consistent way to honour both. Reject explicitly.
	if (PrevSegment != NULL)
	{
		MessagePrint(MSG_LEVEL_ERROR,
			"Trajectory chaining not supported for Kepler segments (Stage 8 Part 1.12a).\n");
		return TRAJECTORY_INVALID_TRANSITION;
	}

	// m_TimeSpan is set by AppendTrajectoryKepler before calling SetSegmentParam.
	// Compute and store the t=0 position/velocity so that
	// CTrajectorySegment::InitSegment-style downstream code that inspects
	// m_StartPosVel sees a sensible value.
	double r_eci[3], v_eci[3];
	KeplerToEci(m_Elements, 0.0, r_eci, v_eci);
	EciToEcef(0.0, r_eci, v_eci, m_StartPosVel);

	// Refresh the local frame cached by InitSegment.
	extern CONVERT_MATRIX CalcConvMatrix(KINEMATIC_INFO Position);
	extern void SpeedEcefToLocal(CONVERT_MATRIX, KINEMATIC_INFO, LOCAL_SPEED &);
	m_ConvertMatrix = CalcConvMatrix(m_StartPosVel);
	SpeedEcefToLocal(m_ConvertMatrix, m_StartPosVel, m_LocalSpeed);

	return TRAJECTORY_NO_ERR;
}

KINEMATIC_INFO CTrajectoryKepler::GetPosVel(double RelativeTime)
{
	double r_eci[3], v_eci[3];
	KeplerToEci(m_Elements, RelativeTime, r_eci, v_eci);

	KINEMATIC_INFO PosVel;
	EciToEcef(RelativeTime, r_eci, v_eci, PosVel);
	return PosVel;
}
