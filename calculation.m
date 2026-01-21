clear all; clc;

sym t;
syms qx(t) qy(t) qz(t) qs(t);
syms qx_dot qy_dot qz_dot qs_dot;

T  =    [qs(t)^2 + qx(t)^2 - qy(t)^2 - qz(t)^2 2*(qx(t)*qy(t) - qz(t)*qs(t)) 2*(qx(t)*qz(t) + qy(t)*qs(t));
        2*(qx(t)*qy(t) + qz(t)*qs(t)) qs(t)^2 - qx(t)^2 + qy(t)^2 - qz(t)^2 2*(qy(t)*qz(t) - qx(t)*qs(t));
        2*(qx(t)*qz(t) - qy(t)*qs(t)) 2*(qy(t)*qz(t) + qx(t)*qs(t)) qs(t)^2 - qx(t)^2 - qy(t)^2 + qz(t)^2];

qnorm = qx(t)^2 + qy(t)^2 + qz(t)^2 + qs(t)^2;

Omega = transpose(T)*diff(T,t); %body-> inertial
wx = Omega(3,2);
wy = Omega(1,3);
wz = Omega(2,1);

%정리하기
wx = simplify(wx);
wx = collect(wx, [diff(qx(t),t), diff(qy(t),t), diff(qz(t),t), diff(qs(t),t)]);
wx = subs(wx, [diff(qx(t),t), diff(qy(t),t), diff(qz(t),t), diff(qs(t),t)], [qx_dot, qy_dot, qz_dot, qs_dot]);
wx = subs(wx , qnorm, 1)

wy = simplify(wy);
wy = collect(wy, [diff(qx(t),t), diff(qy(t),t), diff(qz(t),t), diff(qs(t),t)]);
wy = subs(wy, [diff(qx(t),t), diff(qy(t),t), diff(qz(t),t), diff(qs(t),t)], [qx_dot, qy_dot, qz_dot, qs_dot]);
wy = subs(wy , qnorm, 1)

wz = simplify(wz);
wz = collect(wz, [diff(qx(t),t), diff(qy(t),t), diff(qz(t),t), diff(qs(t),t)]);
wz = subs(wz, [diff(qx(t),t), diff(qy(t),t), diff(qz(t),t), diff(qs(t),t)], [qx_dot, qy_dot, qz_dot, qs_dot]);
wz = subs(wz , qnorm, 1)