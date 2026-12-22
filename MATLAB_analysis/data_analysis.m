clear
clc
clf
close all

data = readtable('simulation_metrics_kincade.csv');

figure(1)
plot(data.Timestep, data.IoU*100,LineWidth=2)
xlabel('Timestep/hrs')
ylabel('IoU/%')
title('IoU Over Time, Kincade')
grid on

figure(2)
plot(data.Timestep, data.ModelledArea_km_2_, Color="red",LineWidth=2)
hold on
plot(data.Timestep, data.ObservedArea_km_2_, Color="blue",LineWidth=2)
hold off
xlabel('Timestep/hrs')
ylabel('Area/km^2')
title('Area Over Time, Kincade')
legend('Modelled Area', 'Observed Area', Location='best')
grid on

figure(3)
scatter(data.ModelledArea_km_2_, data.ObservedArea_km_2_, 'x')
hold on
p = polyfit(data.ModelledArea_km_2_,data.ObservedArea_km_2_,1);
xFit = linspace(min(data.ModelledArea_km_2_),max(data.ModelledArea_km_2_),100);
plot(xFit,polyval(p,xFit),'r-','LineWidth',2)
hold off

[R,P] = corrcoef(data.ModelledArea_km_2_, data.ObservedArea_km_2_);
r = R(1,2);
pValue = P(1,2);

title(sprintf('Modelled vs Observed Area, Kincade\nr = %.3f, p = %.4g', r, pValue))
xlabel('Modelled Area/km^2')
ylabel('Observed Area/km^2')
legend('Data', 'Linear fit', Location='northwest')
grid on
axis equal
axis square

