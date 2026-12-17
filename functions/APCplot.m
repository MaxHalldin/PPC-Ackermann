function APCplot(traj, ts, Y, U, inputs, S, param)
%UNTITLED2 Summary of this function goes here
%   Detailed explanation goes here
arguments (Input)
    traj
    ts
    Y
    U
    inputs
    S
    param
end

arguments (Output)
end

rmse = RMS(Y(1:2,:),[traj(1,:);traj(2,:)]);
disp("RMSE = " + rmse +".")

figure
hold on
plot(Y(1,:),Y(2,:))
plot(traj(1,:),traj(2,:),':')
grid on
ylabel('X_1(t)')
xlabel('X_2(t)')
legend('Estimated path', 'True path')
t1 = ['Path tracking, RMSE(X) = ', num2str(rmse,'%.3e')];
title(t1, Interpreter="latex")
hold off

figure
subplot(2,1,1);
plot(ts,Y(1,:)-traj(1,:),ts,Y(7,:),':')
lgd1 = legend('$e_1$','$\hat{e}_1$');
xlabel('t')
grid on
rms = RMS( Y(7,:),Y(1,:)-traj(1,:) );
t1 = ['RMSE($e_1$-$\hat{e}_1$) = ', num2str(rms,'%.3e')];
title(t1, 'interpreter', 'latex')
subplot(2,1,2);
plot(ts,Y(2,:)-traj(2,:),ts,Y(8,:),':')
lgd2 = legend('$e_2$','$\hat{e}_2$');
xlabel('t')
grid on
rms = RMS( Y(8,:),Y(2,:)-traj(2,:) );
t2 =['RMSE($e_2$-$\hat{e}_2$) = ', num2str(rms,'%.3e')];
title(t2, Interpreter="latex")
sgtitle('Error estimation')
set(lgd1, 'interpreter', 'latex')
set(lgd2, 'interpreter', 'latex')

figure
subplot(2,1,1);
plot(ts,Y(1,:),ts,traj(1,:),':')
grid on
xlabel('t')
ylabel('y_1')
legend('Actual path', 'Reference path')
rms = RMS(Y(1,:),traj(1,:));
t1 = ['RMSE($e_1$) = ', num2str(rms,'%.3e')];
title(t1, 'interpreter', 'latex');
subplot(2,1,2);
plot(ts,Y(2,:),ts,traj(2,:),':')
grid on
xlabel('t')
ylabel('y_2')
legend('Actual path', 'Reference path')
rms = RMS(Y(2,:),traj(2,:));
t2 = ['RMSE($e_2$) = ', num2str(rms,'%.3e')];
title(t2, 'interpreter', 'latex');
sgtitle("Coordinate tracking")

figure
subplot(2,1,1);
hold on
plot(ts,inputs(2,:))
plot(ts,inputs(1,:))
if (isscalar(param.Fbar))
    yline([-param.Fbar,param.Fbar],'--')
    ylim([-3*param.Fbar 3*param.Fbar])
else
    yline([param.Fbar(1),param.Fbar(2)],'--')
    ylim([2*param.Fbar(1) 2*param.Fbar(2)])
end
grid on
xlabel('t')
title('F')
legend('Unconstrained', 'Constrained')
hold off
subplot(2,1,2);
hold on
plot(ts,inputs(4,:))
plot(ts,inputs(3,:))
if (isscalar(param.phidotbar))
    yline([-param.phidotbar,param.phidotbar],'--')
    ylim([-3*param.phidotbar 3*param.phidotbar])
else
    yline([param.phidotbar(1),param.phidotbar(2)],'--')
    ylim([2*param.phidotbar(1) 2*param.phidotbar(2)])
end
grid on
xlabel('t')
t = '$\dot{\phi}$';
title(t,'interpreter', 'latex')
legend('Unconstrained', 'Constrained')
hold off
sgtitle('Input saturation')

figure
subplot(2,2,1);
hold on
plot(ts,S(1,:))
plot(ts,Y(1,:)-traj(1,:))
plot(ts,Y(13,:),'b')
plot(ts,-Y(13,:),'b')
grid on
xlabel('t')
legend('s_1','e_1','\rho_1')
hold off
subplot(2,2,3);
hold on
plot(ts,S(2,:))
plot(ts,Y(2,:)-traj(2,:))
plot(ts,Y(14,:),'b')
plot(ts,-Y(14,:),'b')
grid on
xlabel('t')
legend('s_2','e_2','\rho_2')
hold off
subplot(2,2,2);
hold on
plot(ts,S(1,:))
plot(ts,Y(1,:)-traj(1,:))
plot(ts,Y(13,:),'b')
plot(ts,-Y(13,:),'b')
grid on
xlabel('t')
legend('s_1','e_1','\rho_1')
ylim([-2*param.rho_inf(1),2*param.rho_inf(1)])
hold off
subplot(2,2,4);
hold on
plot(ts,S(2,:))
plot(ts,Y(2,:)-traj(2,:))
plot(ts,Y(14,:),'b')
plot(ts,-Y(14,:),'b')
grid on
xlabel('t')
legend('s_2','e_2','\rho_2')
ylim([-2*param.rho_inf(2),2*param.rho_inf(2)])
hold off
sgtitle('Adaptive performance funnels')

figure
subplot(2,1,1);
hold on
plot(ts,U(1,:))
plot(ts,U(3,:))
grid on
xlabel('t')
legend('u_1','u_{d,1}')
hold off
subplot(2,1,2);
hold on
plot(ts,U(2,:))
plot(ts,U(4,:))
grid on
xlabel('t')
legend('u_2','u_{d,2}')
hold off
sgtitle('Flat control inputs')

end