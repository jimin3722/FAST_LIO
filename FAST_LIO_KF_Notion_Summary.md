# FAST-LIO Kalman Filter 코드 정리

## 1. 전체 흐름

FAST-LIO의 Kalman Filter는 Error-State Iterated EKF 구조이다.

전체 처리 흐름은 크게 두 단계로 나뉜다.

```text
IMU propagation
→ LiDAR scan undistortion
→ LiDAR-map matching
→ iterated EKF correction
→ map update
```

주요 호출 흐름:

```cpp
p_imu->Process(Measures, kf, feats_undistort);
state_point = kf.get_x();

kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);
state_point = kf.get_x();
```

위치:

```text
src/laserMapping.cpp
```

첫 번째 `state_point = kf.get_x()`는 IMU propagation 이후의 예측 상태이다.  
두 번째 `state_point = kf.get_x()`는 LiDAR correction 이후의 보정 상태이다.

---

## 2. EKF 객체

```cpp
esekfom::esekf<state_ikfom, 12, input_ikfom> kf;
```

의미:

```text
state_ikfom : EKF가 추정하는 상태 타입
12          : process noise 차원
input_ikfom : IMU 입력 타입
```

process noise 12차원:

```text
gyro noise      3
acc noise       3
gyro bias noise 3
acc bias noise  3
-----------------
total           12
```

---

## 3. 상태 벡터

`state_ikfom`은 `include/use-ikfom.hpp`에 정의되어 있다.

```cpp
MTK_BUILD_MANIFOLD(state_ikfom,
((vect3, pos))
((SO3, rot))
((SO3, offset_R_L_I))
((vect3, offset_T_L_I))
((vect3, vel))
((vect3, bg))
((vect3, ba))
((S2, grav))
);
```

상태 구성:

```text
pos            3
rot            3
offset_R_L_I   3
offset_T_L_I   3
vel            3
bg             3
ba             3
grav           2
----------------
error-state    23
```

중요한 점:

```text
grav nominal 표현 = 3D vector
grav error 표현   = S2 tangent space의 2D
```

즉 중력은 실제 계산에서는 `[gx, gy, gz]`로 쓰이지만, 크기 `|g| = 9.81`은 고정되어 있으므로 자유도는 2이다.

---

## 4. n과 m 차원

`esekfom.hpp` 안에서:

```cpp
enum {
    n = state::DOF,
    m = state::DIM,
    l = measurement::DOF
};
```

의미:

```text
n = error-state 차원
m = nominal derivative flat 차원
```

FAST-LIO에서는:

```text
n = 23
m = 24
```

이유는 `grav` 때문이다.

```text
S2 grav:
DIM = 3
DOF = 2
```

그래서:

```cpp
get_f()  -> 24 x 1
df_dx()  -> 24 x 23
df_dw()  -> 24 x 12
```

---

## 5. EKF 모델 등록

`main()`에서 EKF에 모델 함수를 등록한다.

```cpp
kf.init_dyn_share(get_f, df_dx, df_dw, h_share_model, NUM_MAX_ITERATIONS, epsi);
```

의미:

```text
get_f         : nominal state propagation model
df_dx         : process model Jacobian wrt error-state
df_dw         : process model Jacobian wrt process noise
h_share_model : LiDAR measurement model
NUM_MAX_ITERATIONS : iterated EKF correction 반복 횟수
epsi          : 수렴 기준
```

이후 `predict()` 안에서는:

```cpp
flatted_state f_ = f(x_, i_in);
cov_ f_x_ = f_x(x_, i_in);
Matrix<scalar_type, m, process_noise_dof> f_w_ = f_w(x_, i_in);
```

처럼 호출된다.

실제로는:

```cpp
f   == get_f
f_x == df_dx
f_w == df_dw
```

이다.

---

## 6. IMU 초기화

위치:

```text
src/IMU_Processing.hpp
```

함수:

```cpp
void ImuProcess::IMU_init(...)
```

역할:

```text
초기 IMU 평균 계산
gyro bias 초기값 계산
중력 방향 초기화
LiDAR-IMU extrinsic 초기화
초기 covariance P 설정
```

초기화 중에는 `Process()`가 호출될 때마다 `IMU_init()`이 반복 실행된다.

```cpp
if (imu_need_init_)
{
    IMU_init(meas, kf_state, init_iter_num);
}
```

단위는 IMU sample 하나가 아니라 `MeasureGroup` 단위이다.

```text
LiDAR 한 프레임
+ 그 시간 구간의 IMU 여러 개
= MeasureGroup
```

초기화 완료 조건:

```cpp
if (init_iter_num > MAX_INI_COUNT)
{
    imu_need_init_ = false;
}
```

---

## 7. get_f: nominal 상태 미분 함수

위치:

```text
include/use-ikfom.hpp
```

함수:

```cpp
Eigen::Matrix<double, 24, 1> get_f(state_ikfom &s, const input_ikfom &in)
```

의미:

```text
x_dot = f(x, u)
```

즉 nominal state에 대한 연속시간 상태 미분 함수이다.

주요 식:

```cpp
omega = gyro_measured - bg;
a_inertial = R * (acc_measured - ba);

pos_dot = vel;
rot_dot = omega;
vel_dot = R * (acc - ba) + grav;
```

코드:

```cpp
res(i)      = s.vel[i];
res(i + 3)  = omega[i];
res(i + 12) = a_inertial[i] + s.grav[i];
```

주의:

```text
get_f()는 위치 변화량을 직접 계산하지 않는다.
즉 p = p0 + v*dt + 0.5*a*dt^2 형태가 아니다.

get_f()는 미분값만 반환한다.
p_dot = v
v_dot = a
```

실제 dt 적분은 `predict()`에서 수행된다.

```cpp
x_.oplus(f_, dt);
```

---

## 8. 왜 0.5*a*dt^2가 없는가

`get_f()`는 이산시간 변위 함수가 아니라 연속시간 미분 함수이다.

따라서:

```cpp
res(i) = s.vel[i];
```

는:

```text
pos_new = pos + vel*dt
```

를 직접 의미하는 게 아니라:

```text
pos_dot = vel
```

을 의미한다.

`0.5*a*dt^2`는 위치를 직접 이산 적분할 때 나오는 항이다.

```text
p_new = p_old + v*dt + 0.5*a*dt^2
```

FAST-LIO의 EKF propagation에서는:

```text
p_dot = v
v_dot = a
```

를 짧은 IMU 간격으로 반복 적분한다.

반면 LiDAR undistortion에서는 점 위치를 직접 보정하므로 다음 식이 사용된다.

```cpp
T_ei = pos_imu + vel_imu * dt + 0.5 * acc_imu * dt * dt - imu_state.pos;
```

---

## 9. df_dx: 상태에 대한 Jacobian

함수:

```cpp
Eigen::Matrix<double, 24, 23> df_dx(state_ikfom &s, const input_ikfom &in)
```

의미:

```text
df / d(error-state)
```

크기:

```text
f 차원          = 24
error-state 차원 = 23
df_dx           = 24 x 23
```

주요 블록:

```cpp
cov.block<3, 3>(0, 12) = I;
```

의미:

```text
∂pos_dot / ∂vel = I
```

위치 미분은 속도이기 때문이다.

```cpp
cov.block<3, 3>(12, 3) = -R * hat(acc - ba);
```

의미:

```text
∂vel_dot / ∂rot_error
```

속도 미분:

```text
vel_dot = R * (acc - ba) + g
```

자세가 틀어지면 body-frame 가속도를 world-frame으로 변환하는 결과가 바뀐다.

작은 회전 오차에 대해:

```text
R * Exp(δθ) * a ≈ R * (I - hat(a)δθ)
```

따라서:

```text
∂(R*a) / ∂δθ = -R*hat(a)
```

```cpp
cov.block<3, 3>(12, 18) = -R;
```

의미:

```text
∂vel_dot / ∂ba
```

왜냐하면:

```text
vel_dot = R * (acc - ba) + g
```

이므로:

```text
∂vel_dot / ∂ba = -R
```

```cpp
cov.block<3, 2>(12, 21) = grav_matrix;
```

의미:

```text
∂vel_dot / ∂grav_error
```

중력 nominal 값은 3D이지만 error는 S2 접평면의 2D이다.  
따라서 `3 x 2` Jacobian이 들어간다.

---

## 10. df_dw: noise에 대한 Jacobian

함수:

```cpp
Eigen::Matrix<double, 24, 12> df_dw(state_ikfom &s, const input_ikfom &in)
```

의미:

```text
df / dw
```

즉 nominal dynamics에 process noise가 어떻게 들어가는지를 나타낸다.

ESKF 관점에서는:

```text
δx_dot = F δx + G w
```

여기서:

```text
G = df_dw
```

주요 블록:

```cpp
cov.block<3, 3>(12, 3) = -R;
```

가속도 노이즈가 속도 미분에 들어가는 방식이다.

```cpp
cov.block<3, 3>(3, 0) = -I;
```

gyro 노이즈가 회전 미분에 들어가는 방식이다.

```cpp
cov.block<3, 3>(15, 6) = I;
cov.block<3, 3>(18, 9) = I;
```

gyro bias와 acc bias의 random walk noise이다.

---

## 11. noise를 왜 직접 빼지 않는가

IMU 모델:

```text
gyro_meas = gyro_true + bg + ng
acc_meas  = acc_true  + ba + na
```

코드에서는 bias만 뺀다.

```cpp
gyro_true ≈ gyro_meas - bg
acc_true  ≈ acc_meas - ba
```

noise는 매 순간 실제 값을 알 수 없으므로 직접 빼지 않는다.

대신 covariance propagation에 반영한다.

```cpp
P = F * P * F^T + G * Q * G^T
```

정리:

```text
bias  : 상태로 추정 가능 → 측정값에서 제거
noise : 순간값을 알 수 없음 → Q로 불확실성에 반영
```

---

## 12. predict: IMU propagation 본체

위치:

```text
include/IKFoM_toolkit/esekfom/esekfom.hpp
```

함수:

```cpp
void predict(double &dt, processnoisecovariance &Q, const input &i_in)
```

흐름:

```cpp
flatted_state f_ = f(x_, i_in);
cov_ f_x_ = f_x(x_, i_in);
Matrix<scalar_type, m, process_noise_dof> f_w_ = f_w(x_, i_in);

x_.oplus(f_, dt);
```

의미:

```text
1. get_f로 nominal state derivative 계산
2. df_dx로 상태 Jacobian 계산
3. df_dw로 noise Jacobian 계산
4. x_.oplus(f_, dt)로 nominal state propagation
5. P = FPF^T + GQG^T 로 covariance propagation
```

covariance propagation:

```cpp
F_x1 += f_x_final * dt;
P_ = F_x1 * P_ * F_x1.transpose()
   + (dt * f_w_final) * Q * (dt * f_w_final).transpose();
```

---

## 13. IMU pose 리스트와 undistortion

`IMUpose`는 LiDAR scan undistortion을 위한 pose history이다.

위치:

```text
src/IMU_Processing.hpp
```

흐름:

```cpp
kf_state.predict(dt, Q, in);
imu_state = kf_state.get_x();
IMUpose.push_back(...);
```

IMU timestamp마다 propagation한 pose를 저장한다.

그 다음 LiDAR point를 뒤에서부터 순회하면서 각 point timestamp에 맞는 pose로 보정한다.

```cpp
for (auto it_kp = IMUpose.end() - 1; it_kp != IMUpose.begin(); it_kp--)
```

목적:

```text
LiDAR 한 scan 안에서 센서가 움직이며 생긴 motion distortion 제거
```

---

## 14. LiDAR correction

LiDAR correction은 main loop에서 수행된다.

```cpp
kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);
```

이 update가 실제 EKF correction이다.

measurement 구성은 `h_share_model()`에서 한다.

```cpp
void h_share_model(state_ikfom &s, esekfom::dyn_share_datastruct<double> &ekfom_data)
```

역할:

```text
현재 LiDAR point를 world frame으로 변환
ikd-tree에서 map nearest points 검색
nearest points로 local plane fitting
point-to-plane residual 계산
measurement Jacobian H 계산
```

residual:

```text
r = n^T * p_world + d
```

코드:

```cpp
ekfom_data.h(i) = -norm_p.intensity;
```

Jacobian:

```cpp
ekfom_data.h_x.block<1, 12>(i,0)
```

상태 중 LiDAR measurement가 직접 보는 항목:

```text
position
rotation
extrinsic rotation
extrinsic translation
```

---

## 15. propagation과 correction 구분

```text
IMU propagation
```

```cpp
p_imu->Process(Measures, kf, feats_undistort);
kf_state.predict(dt, Q, in);
```

역할:

```text
IMU로 nominal state와 covariance를 시간 전파
LiDAR scan undistortion 수행
```

```text
LiDAR correction
```

```cpp
kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);
```

역할:

```text
LiDAR point-to-plane residual로 EKF 상태 보정
```

---

## 16. 한 줄 요약

FAST-LIO의 KF 부분은 다음 구조이다.

```text
IMU:
get_f, df_dx, df_dw를 이용해 ESKF propagation 수행

LiDAR:
h_share_model에서 point-to-plane residual과 H 구성
update_iterated_dyn_share_modified에서 iterated EKF correction 수행

State:
nominal state는 manifold 위에서 전파
error-state covariance는 tangent space에서 전파
```

---

## 17. get_f 기준 df_dx, df_dw 행렬과 유도

### 17.1 상태와 입력 정의

코드의 nominal dynamics는 다음과 같다.

```text
p_dot = v
R_dot = R * Exp((omega_m - b_g) dt)
v_dot = R * (a_m - b_a) + g
b_g_dot = 0
b_a_dot = 0
g_dot = 0
```

코드에서는 연속시간 미분 벡터 `f`를 다음 순서로 둔다.

```text
f rows, total 24:

0:2    p_dot
3:5    rot_dot
6:8    offset_R_dot
9:11   offset_T_dot
12:14  v_dot
15:17  bg_dot
18:20  ba_dot
21:23  grav_dot
```

error-state column 순서는 다음과 같다.

```text
delta x columns, total 23:

0:2    delta p
3:5    delta theta
6:8    delta offset_R
9:11   delta offset_T
12:14  delta v
15:17  delta bg
18:20  delta ba
21:22  delta grav
```

여기서 gravity는 nominal로는 3D 벡터지만, error는 S2 tangent space의 2D이다.

편의를 위해 다음처럼 둔다.

```text
R = s.rot.toRotationMatrix()
a = a_m - b_a
omega = omega_m - b_g
G_g = S2_Mx(g)   // 3x2 gravity tangent basis
```

---

### 17.2 get_f 행렬 형태

`get_f()`가 반환하는 24x1 벡터는 다음과 같다.

```text
f(x, u) =

[ v                         ]  p_dot
[ omega_m - b_g             ]  rot_dot
[ 0                         ]  offset_R_dot
[ 0                         ]  offset_T_dot
[ R * (a_m - b_a) + g       ]  v_dot
[ 0                         ]  bg_dot
[ 0                         ]  ba_dot
[ 0                         ]  grav_dot
```

코드 대응:

```cpp
res(i)      = s.vel[i];
res(i + 3)  = omega[i];
res(i + 12) = a_inertial[i] + s.grav[i];
```

---

### 17.3 df_dx 행렬

`df_dx`는 다음 크기이다.

```text
df_dx = partial f / partial delta x
size  = 24 x 23
```

전체 block matrix는 다음과 같다.

```text
             delta p  delta theta  delta offset_R  delta offset_T  delta v  delta bg  delta ba  delta grav
             3        3            3               3               3        3         3         2

p_dot      [ 0        0            0               0               I        0         0         0   ]
rot_dot    [ 0        0            0               0               0       -I         0         0   ]
offR_dot   [ 0        0            0               0               0        0         0         0   ]
offT_dot   [ 0        0            0               0               0        0         0         0   ]
v_dot      [ 0       -R*hat(a)     0               0               0        0        -R         G_g ]
bg_dot     [ 0        0            0               0               0        0         0         0   ]
ba_dot     [ 0        0            0               0               0        0         0         0   ]
grav_dot   [ 0        0            0               0               0        0         0         0   ]
```

코드 대응:

```cpp
cov.template block<3, 3>(0, 12) = Eigen::Matrix3d::Identity();
cov.template block<3, 3>(12, 3) = -s.rot.toRotationMatrix() * MTK::hat(acc_);
cov.template block<3, 3>(12, 18) = -s.rot.toRotationMatrix();
cov.template block<3, 2>(12, 21) = grav_matrix;
cov.template block<3, 3>(3, 15) = -Eigen::Matrix3d::Identity();
```

---

### 17.4 df_dx 유도

#### p_dot에 대한 미분

```text
p_dot = v
```

따라서:

```text
partial p_dot / partial delta v = I
```

코드:

```cpp
cov.block<3, 3>(0, 12) = I;
```

#### rot_dot에 대한 미분

```text
rot_dot = omega_m - b_g
```

따라서:

```text
partial rot_dot / partial delta b_g = -I
```

코드:

```cpp
cov.block<3, 3>(3, 15) = -I;
```

#### v_dot을 rotation error에 대해 미분

속도 미분은:

```text
v_dot = R * a + g
a = a_m - b_a
```

작은 회전 오차 `delta theta`에 대해 right perturbation을 쓰면:

```text
R(delta theta) * a ~= R * Exp(delta theta) * a
                  ~= R * (I + hat(delta theta)) * a
                  =  R*a + R*(delta theta x a)
```

외적 항을 바꾸면:

```text
delta theta x a = -a x delta theta = -hat(a) * delta theta
```

따라서:

```text
delta(R*a) ~= -R * hat(a) * delta theta
```

따라서:

```text
partial v_dot / partial delta theta = -R * hat(a)
```

코드:

```cpp
cov.block<3, 3>(12, 3) = -R * hat(acc_);
```

#### v_dot을 accelerometer bias error에 대해 미분

```text
v_dot = R * (a_m - b_a) + g
```

`b_a`에 대해 미분하면:

```text
partial v_dot / partial delta b_a = -R
```

코드:

```cpp
cov.block<3, 3>(12, 18) = -R;
```

#### v_dot을 gravity error에 대해 미분

```text
v_dot = R * (a_m - b_a) + g
```

nominal gravity `g`는 3D이지만, gravity error `delta g`는 S2 tangent space의 2D이다.

S2 tangent error를 3D gravity 변화량으로 올리는 basis를:

```text
G_g = partial g_3D / partial delta g_2D
```

라고 하면:

```text
partial v_dot / partial delta g = G_g
```

코드:

```cpp
s.S2_Mx(grav_matrix, vec, 21);
cov.block<3, 2>(12, 21) = grav_matrix;
```

---

### 17.5 df_dw 행렬

process noise 순서는 다음과 같다.

```text
w columns, total 12:

0:2    n_g
3:5    n_a
6:8    n_bg
9:11   n_ba
```

IMU noise model은 다음처럼 본다.

```text
omega_true = omega_m - b_g - n_g
a_true     = a_m     - b_a - n_a
b_g_dot    = n_bg
b_a_dot    = n_ba
```

따라서 `df_dw`는 다음 크기이다.

```text
df_dw = partial f / partial w
size  = 24 x 12
```

전체 block matrix:

```text
             n_g   n_a   n_bg  n_ba
             3     3     3     3

p_dot      [ 0     0     0     0 ]
rot_dot    [-I     0     0     0 ]
offR_dot   [ 0     0     0     0 ]
offT_dot   [ 0     0     0     0 ]
v_dot      [ 0    -R     0     0 ]
bg_dot     [ 0     0     I     0 ]
ba_dot     [ 0     0     0     I ]
grav_dot   [ 0     0     0     0 ]
```

코드 대응:

```cpp
cov.template block<3, 3>(3, 0) = -Eigen::Matrix3d::Identity();
cov.template block<3, 3>(12, 3) = -s.rot.toRotationMatrix();
cov.template block<3, 3>(15, 6) = Eigen::Matrix3d::Identity();
cov.template block<3, 3>(18, 9) = Eigen::Matrix3d::Identity();
```

---

### 17.6 df_dw 유도

#### gyro noise

```text
rot_dot = omega_m - b_g - n_g
```

따라서:

```text
partial rot_dot / partial n_g = -I
```

#### accelerometer noise

```text
v_dot = R * (a_m - b_a - n_a) + g
```

따라서:

```text
partial v_dot / partial n_a = -R
```

#### gyro bias random walk

```text
b_g_dot = n_bg
```

따라서:

```text
partial b_g_dot / partial n_bg = I
```

#### accelerometer bias random walk

```text
b_a_dot = n_ba
```

따라서:

```text
partial b_a_dot / partial n_ba = I
```

---

### 17.7 EKF covariance propagation에서의 사용

연속시간 error dynamics:

```text
delta x_dot = F * delta x + G * w
```

여기서:

```text
F = df_dx
G = df_dw
```

이산화하면 1차 근사로:

```text
F_d ~= I + F * dt
G_d ~= G * dt
```

코드에서는:

```cpp
F_x1 += f_x_final * dt;
P_ = F_x1 * P_ * F_x1.transpose()
   + (dt * f_w_final) * Q * (dt * f_w_final).transpose();
```

즉:

```text
P_k+1 = F_d * P_k * F_d^T + G_d * Q * G_d^T
```

---

## 18. f_x_final과 manifold Jacobian 보정

### 18.1 왜 f_x_final이 필요한가

`predict()` 안에서는 먼저 raw Jacobian을 계산한다.

```cpp
cov_ f_x_ = f_x(x_, i_in);
Matrix<scalar_type, m, process_noise_dof> f_w_ = f_w(x_, i_in);
```

FAST-LIO에서는:

```text
f_x_ size = m x n = 24 x 23
f_w_ size = m x 12 = 24 x 12
```

하지만 covariance `P_`는 error-state 기준이다.

```text
P_ size = n x n = 23 x 23
```

따라서 covariance propagation에 직접 들어가는 Jacobian은 error-state tangent space 기준이어야 한다.

```text
f_x_final size = n x n
f_w_final size = n x process_noise_dof
```

즉:

```text
f_x_       : nominal/flat derivative 기준 raw Jacobian
f_x_final : error-state tangent 기준 최종 Jacobian
```

---

### 18.2 vector state는 단순 복사

`pos`, `vel`, `bg`, `ba`, `offset_T` 같은 vector 상태는 nominal 표현 차원과 error 차원이 같다.

```text
vect3:
DIM = 3
DOF = 3
```

그래서 단순히 `dim` 위치의 row를 `idx` 위치로 복사한다.

```cpp
f_x_final(idx+j, i) = f_x_(dim+j, i);
f_w_final(idx+j, i) = f_w_(dim+j, i);
```

여기서:

```text
dim : flat derivative f 안에서의 row index
idx : error-state vector 안에서의 row index
```

---

### 18.3 SO3 state는 tangent space 보정 필요

SO3 회전 상태는 단순 덧셈이 아니다.

```text
R_new = R ⊕ delta theta
```

이지:

```text
R_new = R + delta theta
```

가 아니다.

그래서 SO3에 대해서는 propagation 전후 tangent space가 달라진다. 이 차이를 보정하기 위해 `A_matrix()`가 들어간다.

코드:

```cpp
seg_SO3(i) = -1 * f_(dim + i) * dt;
res_temp_SO3 = MTK::A_matrix(seg_SO3);

f_x_final.block<3, 1>(idx, i)
    = res_temp_SO3 * f_x_.block<3, 1>(dim, i);
```

의미:

```text
raw SO3 Jacobian
→ SO3 tangent space 보정
→ error-state covariance propagation용 Jacobian
```

즉:

```text
f_x_final_SO3 = A(omega*dt) * f_x_SO3
```

로 볼 수 있다.

`f_w_final`도 같은 이유로 보정한다.

```cpp
f_w_final.block<3, 1>(idx, i)
    = res_temp_SO3 * f_w_.block<3, 1>(dim, i);
```

---

### 18.4 S2 state는 3D에서 2D tangent로 투영

gravity는 `S2` 상태이다.

```text
nominal gravity 표현 = 3D
error gravity 표현   = 2D tangent
```

따라서 raw Jacobian에서는 S2 변화량이 3D row로 나오지만, covariance propagation에서는 2D error row로 들어가야 한다.

코드:

```cpp
x_.S2_Nx_yy(Nx, idx);
x_before.S2_Mx(Mx, vec, idx);

res_temp_S2 =
    -Nx * res.toRotationMatrix()
        * x_before_hat
        * MTK::A_matrix(seg_S2).transpose();

f_x_final.block<2, 1>(idx, i)
    = res_temp_S2 * f_x_.block<3, 1>(dim, i);
```

의미:

```text
f_x_.block<3,1>
= nominal S2의 3D 변화량 기준 Jacobian

res_temp_S2
= 3D 변화량을 2D tangent error로 변환하는 Jacobian

f_x_final.block<2,1>
= EKF covariance에 들어갈 2D gravity error Jacobian
```

즉:

```text
f_x_final_S2 = projection_3D_to_2D * f_x_S2
```

이다.

---

### 18.5 최종 covariance propagation

SO3/S2 보정이 끝난 뒤에야 다음 식을 적용할 수 있다.

```cpp
F_x1 += f_x_final * dt;
P_ = F_x1 * P_ * F_x1.transpose()
   + (dt * f_w_final) * Q * (dt * f_w_final).transpose();
```

정리:

```text
f_x_:
get_f를 미분한 raw Jacobian

f_x_final:
manifold 상태의 tangent space 변환까지 반영한 최종 Jacobian

res_temp_SO3:
SO3 tangent propagation 보정

res_temp_S2:
S2 3D nominal 변화량을 2D tangent error로 투영
```

---

## 19. f_x_final 변환 행렬과 유도

### 19.1 문제 정의

`df_dx()`가 반환하는 raw Jacobian은 다음 형태이다.

```text
f_x_ = partial f_flat / partial delta x
```

크기:

```text
f_x_ : m x n = 24 x 23
```

하지만 covariance propagation에는 error-state의 시간 변화가 필요하다.

```text
delta x_dot = F * delta x + G * w
```

여기서 필요한 행렬은:

```text
F = partial delta x_dot / partial delta x
```

크기:

```text
F : n x n = 23 x 23
```

따라서 `f_x_`를 바로 쓸 수 없고, 다음 변환이 필요하다.

```text
f_x_final = J_manifold * f_x_
```

여기서 `J_manifold`는 flat derivative 24차원을 error-state derivative 23차원으로 바꾸는 행렬이다.

```text
J_manifold : 23 x 24
f_x_       : 24 x 23
f_x_final  : 23 x 23
```

---

### 19.2 전체 변환 행렬 구조

상태 순서:

```text
flat derivative rows, 24:

p       3
R       3
R_LI    3
t_LI    3
v       3
b_g     3
b_a     3
g       3
```

error-state rows, 23:

```text
delta p       3
delta R       3
delta R_LI    3
delta t_LI    3
delta v       3
delta b_g     3
delta b_a     3
delta g       2
```

따라서 `J_manifold`는 block diagonal 형태로 볼 수 있다.

```text
J_manifold =

diag(
  I3,              // pos
  J_SO3_rot,       // rot
  J_SO3_ext,       // offset_R_L_I
  I3,              // offset_T_L_I
  I3,              // vel
  I3,              // bg
  I3,              // ba
  J_S2             // grav, 2x3
)
```

차원:

```text
I3 blocks      : 3x3
J_SO3_*        : 3x3
J_S2           : 2x3
J_manifold     : 23x24
```

그래서:

```text
f_x_final = J_manifold * f_x_
f_w_final = J_manifold * f_w_
```

코드는 이 전체 행렬을 직접 만들지 않고, 각 manifold block만 따로 곱해서 넣는다.

---

### 19.3 vector state 증명

vector state는 다음처럼 더해진다.

```text
x_new = x + f_x * dt
```

error도 같은 좌표계의 vector이다.

```text
delta x_new = delta x + delta f * dt
```

따라서 flat derivative와 error derivative가 같다.

```text
partial delta x_dot / partial f_flat = I
```

그래서 vector block은 단순 복사이다.

```cpp
f_x_final(idx+j, i) = f_x_(dim+j, i);
```

행렬로 쓰면:

```text
J_vector = I3
f_x_final_vector = I3 * f_x_vector
```

---

### 19.4 SO3 변환 행렬

SO3 상태는 vector 덧셈이 아니라 회전 합성으로 전파된다.

```text
R_new = R * Exp(phi)
```

여기서:

```text
phi = omega * dt
```

error-state는 tangent space의 작은 회전이다.

전파 전 error:

```text
R_true = R * Exp(delta theta)
```

전파 후 nominal:

```text
R_new = R * Exp(phi)
```

전파 후 true:

```text
R_true_new
  = R * Exp(delta theta) * Exp(phi + delta phi)
```

전파 후 error `delta theta_new`는:

```text
R_true_new = R_new * Exp(delta theta_new)
```

이므로:

```text
Exp(delta theta_new)
  = Exp(phi)^-1 * Exp(delta theta) * Exp(phi + delta phi)
```

작은 오차에 대해 1차 근사를 적용하면, 전파 전후 tangent 좌표가 그대로 같지 않고 right Jacobian 계열 보정이 들어간다.

코드에서는 이 보정이:

```cpp
seg_SO3 = -f_SO3 * dt;
J_SO3 = A_matrix(seg_SO3);
```

이다.

따라서 raw SO3 Jacobian은 다음처럼 변환된다.

```text
f_x_final_SO3 = J_SO3 * f_x_SO3
f_w_final_SO3 = J_SO3 * f_w_SO3
```

행렬 크기:

```text
J_SO3        : 3x3
f_x_SO3      : 3xn
f_x_final    : 3xn
```

코드:

```cpp
res_temp_SO3 = MTK::A_matrix(seg_SO3);

f_x_final.block<3,1>(idx, i)
    = res_temp_SO3 * f_x_.block<3,1>(dim, i);

f_w_final.block<3,1>(idx, i)
    = res_temp_SO3 * f_w_.block<3,1>(dim, i);
```

즉 `res_temp_SO3`는:

```text
partial delta theta_dot / partial f_SO3_flat
```

역할을 하는 3x3 tangent 변환 행렬이다.

---

### 19.5 SO3에서 F_x1 블록도 따로 보정하는 이유

SO3 block에서는 `f_x_final`만 보정하는 것이 아니라 `F_x1`의 대각 block도 바꾼다.

```cpp
F_x1.block<3,3>(idx, idx) = res.toRotationMatrix();
```

이 항은 다음 부분에 해당한다.

```text
delta theta_new ~= Exp(-phi) * delta theta + ...
```

즉 이전 회전 error 자체가 propagation 후 tangent space에서 어떻게 표현되는지 나타내는 항이다.

전체 이산 error propagation을 쓰면:

```text
delta x_new ~= F_x1 * delta x + f_x_final * dt * delta x
```

그래서 코드에서는:

```cpp
F_x1 += f_x_final * dt;
```

로 합친다.

SO3의 경우 `F_x1`의 해당 block이 단순 `I3`가 아니라:

```text
Exp(-omega dt)
```

계열 회전 행렬이 된다.

---

### 19.6 S2 변환 행렬

S2 상태의 대표 예는 gravity이다.

```text
g nominal : 3D vector
delta g   : 2D tangent vector
```

S2 nominal update를 단순화해서 쓰면:

```text
g_new = Exp(phi) * g
```

여기서 `phi`는 3D 회전 벡터 형태의 변화량이다.

S2 error는 3D가 아니라 현재 구면 위 점의 tangent basis에서 표현된다.

전파 전:

```text
delta g_3D = Mx_before * delta alpha
```

여기서:

```text
Mx_before : 3x2
delta alpha : 2x1
```

전파 후에는 새로운 tangent basis로 다시 투영해야 한다.

```text
delta alpha_new = Nx_new * delta g_3D_new
```

여기서:

```text
Nx_new : 2x3
```

따라서 S2 error 전파의 기본 변환은:

```text
delta alpha_new
  = Nx_new * R_phi * Mx_before * delta alpha
```

그래서 `F_x1`의 S2 block은:

```text
J_S2_state = Nx_new * R_phi * Mx_before
```

코드:

```cpp
x_.S2_Nx_yy(Nx, idx);
x_before.S2_Mx(Mx, vec, idx);

F_x1.block<2,2>(idx, idx)
    = Nx * res.toRotationMatrix() * Mx;
```

---

### 19.7 S2에서 f_x_final에 들어가는 res_temp_S2

`f_x_`의 S2 row는 flat 3D 변화량 기준이다.

```text
f_x_S2 : 3 x n
```

하지만 error-state에 넣으려면 2D tangent 변화량이어야 한다.

```text
f_x_final_S2 : 2 x n
```

따라서 필요한 것은:

```text
J_S2_dyn = partial delta alpha_dot / partial f_S2_flat
```

코드에서는 이것이:

```cpp
res_temp_S2 =
    -Nx * res.toRotationMatrix()
        * x_before_hat
        * MTK::A_matrix(seg_S2).transpose();
```

이다.

각 항의 의미:

```text
Nx
  3D 변화량을 현재 S2 tangent 2D 좌표로 투영

res.toRotationMatrix()
  S2 nominal propagation 회전

x_before_hat
  기존 S2 벡터와의 외적 관계

A_matrix(seg_S2).transpose()
  Exp(phi)의 작은 변화에 대한 Jacobian 보정
```

따라서:

```text
f_x_final_S2 = J_S2_dyn * f_x_S2
```

코드:

```cpp
f_x_final.block<2,1>(idx, i)
    = res_temp_S2 * f_x_.block<3,1>(dim, i);
```

차원 확인:

```text
res_temp_S2          : 2x3
f_x_.block<3,1>      : 3x1
f_x_final.block<2,1> : 2x1
```

전체 block으로 보면:

```text
f_x_final_S2 = res_temp_S2 * f_x_S2

(2xn) = (2x3) * (3xn)
```

---

### 19.8 chain rule로 보는 핵심

전체 구조는 chain rule이다.

raw Jacobian:

```text
f_x_ = partial f_flat / partial delta x
```

manifold 변환:

```text
J_manifold = partial delta x_dot / partial f_flat
```

최종 Jacobian:

```text
f_x_final
  = partial delta x_dot / partial delta x
  = partial delta x_dot / partial f_flat
    * partial f_flat / partial delta x
  = J_manifold * f_x_
```

noise도 같다.

```text
f_w_final
  = partial delta x_dot / partial w
  = partial delta x_dot / partial f_flat
    * partial f_flat / partial w
  = J_manifold * f_w_
```

따라서:

```text
vector state:
J = I

SO3 state:
J = A_matrix(-omega dt)

S2 state:
J = -Nx * R_phi * hat(g_before) * A_matrix(phi)^T
```

이렇게 각 상태 타입별로 다른 변환 행렬을 곱해서 `f_x_final`, `f_w_final`을 만든다.

---

## 20. MTK::exp 함수 설명

### 20.1 코드

```cpp
template<class scalar, int n>
scalar exp(vectview<scalar, n> result,
           vectview<const scalar, n> vec,
           const scalar& scale = 1) {
    scalar norm2 = vec.squaredNorm();
    std::pair<scalar, scalar> cos_sinc =
        cos_sinc_sqrt(scale * scale * norm2);
    scalar mult = cos_sinc.second * scale;
    result = mult * vec;
    return cos_sinc.first;
}
```

이 함수는 exponential map을 계산할 때 quaternion의 scalar part와 vector part를 나눠서 만든다.

반환값:

```text
return = cos(theta)
```

출력 인자 `result`:

```text
result = sinc(theta) * scale * vec
```

여기서:

```text
theta = scale * ||vec||
sinc(theta) = sin(theta) / theta
```

---

### 20.2 SO3에서 왜 scale=1/2인가

SO3 회전 벡터를:

```text
phi = theta * axis
```

라고 하면, 이에 대응하는 unit quaternion은:

```text
q = [w, xyz]
  = [cos(theta/2), axis * sin(theta/2)]
```

그런데:

```text
axis = phi / ||phi||
theta = ||phi||
```

이므로:

```text
xyz = phi / ||phi|| * sin(||phi||/2)
    = phi * sin(||phi||/2) / ||phi||
```

코드에서는:

```cpp
MTK::exp(res.vec(), dvec, scale/2)
```

처럼 호출한다.

예를 들어 SO3에서는:

```cpp
res.w() = MTK::exp<scalar, 3>(res.vec(), dvec, scalar(scale/2));
```

따라서:

```text
scale = 1/2
theta = ||dvec|| / 2
```

반환값:

```text
w = cos(||dvec|| / 2)
```

vector part:

```text
xyz = sinc(||dvec|| / 2) * (1/2) * dvec
    = sin(||dvec|| / 2) / (||dvec|| / 2) * (1/2) * dvec
    = sin(||dvec|| / 2) / ||dvec|| * dvec
```

즉 정확히 quaternion exponential map:

```text
q = [cos(||phi||/2),
     sin(||phi||/2)/||phi|| * phi]
```

가 된다.

---

### 20.3 cos_sinc_sqrt 역할

```cpp
std::pair<scalar, scalar> cos_sinc =
    cos_sinc_sqrt(scale * scale * norm2);
```

입력:

```text
scale^2 * ||vec||^2 = theta^2
```

출력:

```text
cos_sinc.first  = cos(theta)
cos_sinc.second = sinc(theta) = sin(theta)/theta
```

작은 각도에서는 `sin(theta)/theta`가 `0/0` 꼴에 가까워져 수치적으로 불안정하다.

그래서 `cos_sinc_sqrt()`는 작은 각도에서 Taylor expansion을 사용한다.

```text
cos(theta)  ~= 1 - theta^2/2 + ...
sinc(theta) ~= 1 - theta^2/6 + ...
```

덕분에 `theta`가 아주 작아도 안정적으로 quaternion을 만들 수 있다.

---

### 20.4 한 줄 요약

```cpp
scalar exp(..., vec, scale)
```

는:

```text
vec로부터 exponential map의 cos/sin 계수를 계산해서
return에는 scalar part cos(theta)를,
result에는 vector part sinc(theta)*scale*vec를 넣는 함수
```

이다.

SO3에서는 이것이 곧:

```text
rotation vector phi
→ unit quaternion [cos(||phi||/2), sin(||phi||/2)/||phi|| * phi]
```

변환이다.

---

## 21. update_iterated_dyn_share_modified 설명

### 21.1 역할

`update_iterated_dyn_share_modified()`는 FAST-LIO의 LiDAR correction 본체이다.

호출 위치:

```cpp
kf.update_iterated_dyn_share_modified(LASER_POINT_COV, solve_H_time);
```

역할:

```text
LiDAR point-to-plane residual
→ measurement Jacobian H
→ iterated ESKF update
→ corrected state x_
→ corrected covariance P_
```

함수 입력:

```cpp
double R
```

는 LiDAR point measurement noise covariance scalar이다.

FAST-LIO에서는:

```cpp
#define LASER_POINT_COV (0.001)
```

---

### 21.2 전체 흐름

```text
1. propagation 직후 상태 x_propagated, P_propagated 저장
2. 현재 x_에서 h_share_model() 호출
3. residual h와 Jacobian H 획득
4. 현재 iterated state와 propagated state의 차이 dx 계산
5. SO3/S2 tangent 좌표계에 맞게 dx, P 보정
6. Kalman gain 관련 항 계산
7. error-state increment dx_ 계산
8. x_.boxplus(dx_)로 상태 보정
9. 수렴 검사
10. 수렴 또는 최대 반복 도달 시 covariance P 갱신
```

---

### 21.3 measurement model 호출

```cpp
h_dyn_share(x_, dyn_share);
```

FAST-LIO에서는 `h_dyn_share`가 `h_share_model()`이다.

여기서 수행되는 일:

```text
현재 state로 LiDAR point를 world frame으로 변환
ikd-tree nearest search
local plane fitting
point-to-plane residual 계산
Jacobian h_x 계산
```

결과:

```cpp
dyn_share.h
dyn_share.h_x
```

의미:

```text
dyn_share.h   = residual vector
dyn_share.h_x = measurement Jacobian H
```

---

### 21.4 propagated state 기준 error 계산

```cpp
x_.boxminus(dx, x_propagated);
dx_new = dx;
```

의미:

```text
dx = x_ ⊖ x_propagated
```

즉 propagation 직후 상태와 현재 iterated state 사이의 error-state이다.

iterated EKF는 measurement model을 여러 번 다시 선형화하므로, 매 반복마다 현재 `x_`가 `x_propagated`에서 얼마나 떨어졌는지 알아야 한다.

---

### 21.5 SO3/S2 tangent 보정

반복 중 현재 state `x_`와 propagated state `x_propagated`의 tangent 좌표계가 다를 수 있다.

그래서 SO3 block은:

```cpp
res_temp_SO3 = MTK::A_matrix(seg_SO3).transpose();
dx_new.block<3,1>(idx,0) = res_temp_SO3 * dx_new.block<3,1>(idx,0);
P_.block<3,1>(idx,i) = res_temp_SO3 * P_.block<3,1>(idx,i);
```

S2 block은:

```cpp
res_temp_S2 = Nx * Mx;
dx_new.block<2,1>(idx,0) = res_temp_S2 * dx_new.block<2,1>(idx,0);
P_.block<2,1>(idx,i) = res_temp_S2 * P_.block<2,1>(idx,i);
```

로 보정한다.

의미:

```text
propagated 기준 error/covariance
→ 현재 iterated linearization 기준 tangent 좌표계로 변환
```

---

### 21.6 Kalman gain 계산

측정 차원이 상태 차원보다 작으면 일반 Kalman gain 형태를 쓴다.

```text
K = P H^T (H P H^T + R I)^-1
```

코드:

```cpp
K_ = P_ * H^T * (H * P_ * H^T / R + I)^-1 / R;
K_h = K_ * h;
K_x = K_ * H;
```

측정 차원이 상태 차원보다 큰 경우에는 information form 형태로 계산한다.

```cpp
P_temp = (P_/R).inverse();
HTH = H^T * H;
P_temp.block<12,12>(0,0) += HTH;
P_inv = P_temp.inverse();

K_h = P_inv.block<n,12>(0,0) * H^T * h;
K_x.block<n,12>(0,0) = P_inv.block<n,12>(0,0) * H^T * H;
```

의미:

```text
K_h : residual h가 만드는 상태 보정량
K_x : Jacobian H가 만드는 update operator
```

FAST-LIO의 LiDAR measurement Jacobian은 앞 12개 error-state에 대해서만 구성된다.

```text
position 3
rotation 3
extrinsic rotation 3
extrinsic translation 3
```

그래서 코드에서 `12` block이 자주 등장한다.

---

### 21.7 iterated EKF increment

```cpp
dx_ = K_h + (K_x - I) * dx_new;
```

의미:

```text
K_h
= measurement residual에 의한 correction

(K_x - I) * dx_new
= 현재 iterated state가 propagated state에서 이미 움직인 양을 고려하는 재선형화 보정항
```

그 다음:

```cpp
x_.boxplus(dx_);
```

로 error-state increment를 manifold nominal state에 적용한다.

---

### 21.8 수렴 검사

```cpp
if (fabs(dx_[i]) > limit[i])
{
    dyn_share.converge = false;
}
```

모든 상태 성분의 update 크기가 `limit`보다 작으면 수렴으로 판단한다.

```cpp
if (dyn_share.converge) t++;
```

수렴이 연속으로 충분히 발생하거나 최대 반복에 도달하면 최종 covariance update로 넘어간다.

---

### 21.9 covariance update

수렴 후:

```cpp
L_ = P_;
```

에서 시작한 뒤, 마지막 `dx_` 적용으로 바뀐 SO3/S2 tangent 좌표계를 다시 보정한다.

최종 covariance update:

```cpp
P_ = L_ - K_x.block<n,12>(0,0) * P_.block<12,n>(0,0);
```

이는 단순화된 covariance update 형태이다.

개념적으로는:

```text
P_new ~= (I - K H) P
```

와 같은 역할이다.

FAST-LIO에서는 H가 앞 12개 error-state에 대해서만 구성되므로:

```text
K_x = K H
```

중 앞 12개 block만 사용한다.

---

### 21.10 한 줄 요약

```text
update_iterated_dyn_share_modified()
= LiDAR residual과 Jacobian을 반복적으로 다시 계산하면서
  ESKF state를 boxplus로 보정하고,
  수렴 후 covariance를 갱신하는 LiDAR correction 함수
```

이다.
