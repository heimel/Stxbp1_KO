a = 1;
u = 0.75;
tau = 0.2;

freq = 25;
dt = 1/freq;
n = 10;
epsc = ones(1,n) * a* u ;

for i = 2:n
    epsc(i) = epsc(i-1)*(1-u)*exp(-dt/tau)+a*u*(1-exp(-dt/tau));
end

plot(1:n,epsc)
ylim([0 a*u])