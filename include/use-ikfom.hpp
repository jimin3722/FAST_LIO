#ifndef USE_IKFOM_H
#define USE_IKFOM_H

#include <IKFoM_toolkit/esekfom/esekfom.hpp>

/// ============================================================
/// [상태 정의 및 매니폴드 설정]
/// - SO3: 회전 행렬(SO(3) 군, 특수직교군)을 나타내는 리 군 타입
///   * 3개 자유도(DoF): roll, pitch, yaw로 표현
///   * 3x3 정규직교행렬: R^T*R = I, det(R) = 1
/// - S2: 단위 구면(sphere) - 중력 벡터를 효율적으로 표현
///   * 2개 자유도(DoF): 3D 중력이지만 크기는 고정(9.8), 방향만 변함
///   * 구 위의 모든 점으로 표현 가능
/// - vect3: 3D 벡터 (위치, 속도, bias 등)
/// ============================================================

typedef MTK::vect<3, double> vect3;
typedef MTK::SO3<double> SO3;
typedef MTK::S2<double, 98090, 10000, 1> S2; 
typedef MTK::vect<1, double> vect1;
typedef MTK::vect<2, double> vect2;

/// state_ikfom: EKF의 상태 벡터 정의 (총 23개 자유도)
/// pos(3) + rot(3) + offset_R_L_I(3) + offset_T_L_I(3) + vel(3) + bg(3) + ba(3) + grav(2) = 23
/// 주의: grav는 실제 계산에서는 3D 벡터로 쓰이지만, 크기(|g|=9.8)는 고정된 S2 매니폴드 상태라 error-state 자유도는 2이다.
MTK_BUILD_MANIFOLD(state_ikfom,
((vect3, pos))              ///< 세계 좌표계에서 센서 위치 (3D)
((SO3, rot))                ///< 세계 좌표계 -> 센서 좌표계 회전 (SO3)
((SO3, offset_R_L_I))       ///< 라이다 -> IMU 상대 회전 (외접 매개변수)
((vect3, offset_T_L_I))     ///< 라이다 -> IMU 상대 위치 (외접 매개변수)
((vect3, vel))              ///< 세계 좌표계에서 속도 (3D)
((vect3, bg))               ///< 자이로 바이어스 (3D)
((vect3, ba))               ///< 가속도 바이어스 (3D)
((S2, grav))                ///< 중력 벡터: nominal 표현은 3D, error 표현은 S2 접평면의 2D
);

/// input_ikfom: IMU 센서 입력
MTK_BUILD_MANIFOLD(input_ikfom,
((vect3, acc))              ///< 가속도 측정값
((vect3, gyro))             ///< 각속도 측정값
);

/// process_noise_ikfom: 프로세스 노이즈 정의
MTK_BUILD_MANIFOLD(process_noise_ikfom,
((vect3, ng))               ///< 자이로 노이즈
((vect3, na))               ///< 가속도 노이즈
((vect3, nbg))              ///< 자이로 바이어스 드리프트 노이즈
((vect3, nba))              ///< 가속도 바이어스 드리프트 노이즈
);

MTK::get_cov<process_noise_ikfom>::type process_noise_cov()
{
	MTK::get_cov<process_noise_ikfom>::type cov = MTK::get_cov<process_noise_ikfom>::type::Zero();
	MTK::setDiagonal<process_noise_ikfom, vect3, 0>(cov, &process_noise_ikfom::ng, 0.0001);// 0.03
	MTK::setDiagonal<process_noise_ikfom, vect3, 3>(cov, &process_noise_ikfom::na, 0.0001); // *dt 0.01 0.01 * dt * dt 0.05
	MTK::setDiagonal<process_noise_ikfom, vect3, 6>(cov, &process_noise_ikfom::nbg, 0.00001); // *dt 0.00001 0.00001 * dt *dt 0.3 //0.001 0.0001 0.01
	MTK::setDiagonal<process_noise_ikfom, vect3, 9>(cov, &process_noise_ikfom::nba, 0.00001);   //0.001 0.05 0.0001/out 0.01
	return cov;
}

/// ============================================================
/// [EKF Prediction (상태 방정식)]
/// get_f: 시간 변화에 따른 상태의 미분 (state derivative)
/// ============================================================
/// 상태 방정식 형태:
///   dx/dt = f(x, u) = [
///     dx = v                         (위치의 미분 = 속도)
///     dv = R*(a - ba) + g            (속도의 미분 = 가속도, 여기서 g는 nominal 3D 중력 벡터)
///     drot = ω                       (회전의 미분 = 각속도)
///     d_bg = 0                       (자이로 바이어스는 상수로 가정)
///     d_ba = 0                       (가속도 바이어스는 상수로 가정)
///     d_g = 0                        (중력은 상수로 가정)
///   ]
/// 주의: get_f()는 이산 변위 p = p0 + v*dt + 0.5*a*dt^2 를 직접 계산하지 않는다.
/// 여기서는 연속시간 미분 p_dot=v, v_dot=a만 반환하고, 실제 dt 적분은 esekf::predict()의 x_.oplus(f_, dt)에서 수행된다.
Eigen::Matrix<double, 24, 1> get_f(state_ikfom &s, const input_ikfom &in)
{
	Eigen::Matrix<double, 24, 1> res = Eigen::Matrix<double, 24, 1>::Zero();
	
	/// omega = gyro_measured - bg (바이어스 제거한 실제 각속도)
	vect3 omega;
	in.gyro.boxminus(omega, s.bg);
	
	/// a_inertial = R * (acc_measured - ba) + g
	/// 센서 좌표계의 가속도를 세계 좌표계로 변환
	/// (주의: 센서는 중력도 함께 측정하므로 나중에 중력을 더함)
	vect3 a_inertial = s.rot * (in.acc-s.ba); 
	
	for(int i = 0; i < 3; i++ ){
		/// 위치 변화량이 아니라 위치의 시간 미분 p_dot이다.
		/// 따라서 0.5*a*dt^2를 넣지 않고, 현재 속도 v만 반환한다.
		res(i) = s.vel[i];                      ///< 위치 변화 = 속도
		res(i + 3) =  omega[i];                 ///< 회전 변화 = 각속도 (SO3의 경우 다르게 처리됨)
		/// s.grav는 S2 상태지만 nominal 값은 [gx, gy, gz] 3D로 저장된다.
		/// 따라서 속도 미분 dv/dt를 계산할 때는 각 축의 중력 성분을 그대로 더한다.
		res(i + 12) = a_inertial[i] + s.grav[i]; ///< 속도 변화 = 회전된 가속도 + 중력
	}
	return res;
}

/// ============================================================
/// [EKF Jacobian: 상태에 대한 편미분 (∂f/∂x)]
/// df_dx(24x23): 상태 미분의 상태에 대한 자코비안
/// ============================================================
/// 역할: EKF의 covariance 행렬 업데이트 시 필요
///   P = F*P*F^T + Q
///   여기서 F ≈ I + dt*df_dx (선형화된 프로세스 모델)
///
/// 블록 구조 (상태 순서: pos[0:3], rot[3:6], offset_R[6:9], offset_T[9:12], 
///            vel[12:15], bg[15:18], ba[18:21], grav[21:23])
Eigen::Matrix<double, 24, 23> df_dx(state_ikfom &s, const input_ikfom &in)
{
	Eigen::Matrix<double, 24, 23> cov = Eigen::Matrix<double, 24, 23>::Zero();
	
	/// ∂(dx)/∂(vel) = I: 위치 미분이 속도에 직접 의존
	cov.template block<3, 3>(0, 12) = Eigen::Matrix3d::Identity();
	
	/// 가속도와 각속도 추출 (바이어스 제거)
	vect3 acc_;
	in.acc.boxminus(acc_, s.ba);
	vect3 omega;
	in.gyro.boxminus(omega, s.bg);
	
	/// ∂(dv)/∂(rot): 회전 변화로 인한 속도 변화
	/// d(R*(a-ba))/dR 계산
	/// hat() 함수: 벡터를 반대칭 행렬(skew-symmetric matrix)로 변환
	/// 예: v = [vx, vy, vz] -> [  0  -vz  vy ]
	///                         [ vz   0  -vx ]
	///                         [-vy  vx   0  ]
	/// ∂(R*a)/∂R ≈ -R*hat(a) (선형화 근사)
	cov.template block<3, 3>(12, 3) = -s.rot.toRotationMatrix()*MTK::hat(acc_);
	
	/// ∂(dv)/∂(ba): 속도 미분이 가속도 바이어스에 의존
	/// d(R*(a-ba))/d(ba) = -R (음의 회전 행렬)
	cov.template block<3, 3>(12, 18) = -s.rot.toRotationMatrix();
	
	/// ∂(dv)/∂(grav_error): 중력 nominal 값은 3D지만 error-state는 S2 접평면의 2D이다.
	/// 그래서 dv(3차원)가 gravity error(2차원)에 대해 어떻게 변하는지 나타내는 3x2 Jacobian이 필요하다.
	/// S2_Mx는 현재 중력 벡터 위치에서 2D tangent error를 3D 중력 변화량으로 올려주는 basis를 만든다.
	Eigen::Matrix<state_ikfom::scalar, 2, 1> vec = Eigen::Matrix<state_ikfom::scalar, 2, 1>::Zero();
	Eigen::Matrix<state_ikfom::scalar, 3, 2> grav_matrix;
	s.S2_Mx(grav_matrix, vec, 21);
	/// velocity dynamics에는 3D 중력이 직접 더해지므로, 이 3x2 basis가 그대로 ∂(dv)/∂(grav_error)가 된다.
	cov.template block<3, 2>(12, 21) =  grav_matrix; 
	
	/// ∂(drot)/∂(bg): 각속도 변화가 자이로 바이어스에 의존
	/// d(gyro - bg)/d(bg) = -I
	cov.template block<3, 3>(3, 15) = -Eigen::Matrix3d::Identity(); 
	
	return cov;
}

/// ============================================================
/// [EKF Jacobian: 노이즈에 대한 편미분 (∂f/∂w)]
/// df_dw(24x12): 상태 미분의 프로세스 노이즈에 대한 자코비안
/// ============================================================
/// 역할: 노이즈 공분산 Q를 상태 공분산 P로 전파
///   P = F*P*F^T + G*Q*G^T
///   여기서 G = df_dw
Eigen::Matrix<double, 24, 12> df_dw(state_ikfom &s, const input_ikfom &in)
{
	Eigen::Matrix<double, 24, 12> cov = Eigen::Matrix<double, 24, 12>::Zero();
	
	/// ∂(dv)/∂(na): 속도 미분이 가속도 노이즈에 의존
	/// d(R*na)/d(na) = -R (음의 회전 행렬)
	cov.template block<3, 3>(12, 3) = -s.rot.toRotationMatrix();
	
	/// ∂(drot)/∂(ng): 회전 미분이 자이로 노이즈에 의존
	/// d(ng)/d(ng) = -I (음의 단위 행렬)
	cov.template block<3, 3>(3, 0) = -Eigen::Matrix3d::Identity();
	
	/// ∂(d_bg)/∂(nbg): 자이로 바이어스 드리프트 = 노이즈
	cov.template block<3, 3>(15, 6) = Eigen::Matrix3d::Identity();
	
	/// ∂(d_ba)/∂(nba): 가속도 바이어스 드리프트 = 노이즈
	cov.template block<3, 3>(18, 9) = Eigen::Matrix3d::Identity();
	
	return cov;
}

vect3 SO3ToEuler(const SO3 &orient) 
{
	Eigen::Matrix<double, 3, 1> _ang;
	Eigen::Vector4d q_data = orient.coeffs().transpose();
	//scalar w=orient.coeffs[3], x=orient.coeffs[0], y=orient.coeffs[1], z=orient.coeffs[2];
	double sqw = q_data[3]*q_data[3];
	double sqx = q_data[0]*q_data[0];
	double sqy = q_data[1]*q_data[1];
	double sqz = q_data[2]*q_data[2];
	double unit = sqx + sqy + sqz + sqw; // if normalized is one, otherwise is correction factor
	double test = q_data[3]*q_data[1] - q_data[2]*q_data[0];

	if (test > 0.49999*unit) { // singularity at north pole
	
		_ang << 2 * std::atan2(q_data[0], q_data[3]), M_PI/2, 0;
		double temp[3] = {_ang[0] * 57.3, _ang[1] * 57.3, _ang[2] * 57.3};
		vect3 euler_ang(temp, 3);
		return euler_ang;
	}
	if (test < -0.49999*unit) { // singularity at south pole
		_ang << -2 * std::atan2(q_data[0], q_data[3]), -M_PI/2, 0;
		double temp[3] = {_ang[0] * 57.3, _ang[1] * 57.3, _ang[2] * 57.3};
		vect3 euler_ang(temp, 3);
		return euler_ang;
	}
		
	_ang <<
			std::atan2(2*q_data[0]*q_data[3]+2*q_data[1]*q_data[2] , -sqx - sqy + sqz + sqw),
			std::asin (2*test/unit),
			std::atan2(2*q_data[2]*q_data[3]+2*q_data[1]*q_data[0] , sqx - sqy - sqz + sqw);
	double temp[3] = {_ang[0] * 57.3, _ang[1] * 57.3, _ang[2] * 57.3};
	vect3 euler_ang(temp, 3);
		// euler_ang[0] = roll, euler_ang[1] = pitch, euler_ang[2] = yaw
	return euler_ang;
}

#endif
