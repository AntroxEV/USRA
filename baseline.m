function y=baseline(a,dt,n)
%--------------------------------------------------------------------------
%Sandro Carbonari (2006) - Function per l'applicazione della baseline
%correction alle time history delle accelerazioni
%--------------------------------------------------------------------------
%INPUT  a :  time history dell'accelerazione;
%       dt:  intervallo di tempo;
%       n :  grado del polinomio con cui effettuare la correzione;
%OUTPUT y :  matrice contenente le time history corrette [time a.corretta v.corretta d.corretto]


time=0:dt:dt*(length(a)-1);
time=time';
if n==0;
vcor=cumtrapz(time,a);
dcor=cumtrapz(time,vcor);
y=[time,a,vcor,dcor,zeros(length(vcor),1)];
else
p=polyfit(time,a,n);
ap=polyval(p,time);
acor=a-ap;
vcor=cumtrapz(time,acor);
dcor=cumtrapz(time,vcor);
y=[time,acor,vcor,dcor,ap];
end