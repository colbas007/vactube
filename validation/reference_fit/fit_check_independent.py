"""НЕЗАВИСИМАЯ проверочная подгонка (чистый Python, без библиотеки vactube).

Назначение: получить эталонные значения параметров, с которыми сравнивается подгонка C3 на реальной модели
из ядра C++. Модель здесь упрощённая: электростатика L0 (V_eff = Vg + Vc + Va/mu), сглаживание у отсечки
(softplus, s = 1.5 kT/q), закон Чайлда 3/2, гладкий минимум с током насыщения (показатель 4), геометрический
перехват сетки (f_geo = 2r/p, сигмоида 0.1 В). Эффект Шоттки НЕ учтён.
Фиксировано: площадь катода, шаг сетки, радиус проволоки (измерены), T = 1050 К, W = 1.31 эВ, lambda = 3.99e-4.
Невязка: (Ia_мод - Ia_даш) / sigma, sigma^2 = (0.006 мА)^2 + (0.01*Ia)^2. Подгонка по анодным кривым.
Запуск: python validation/reference_fit/fit_check_independent.py
"""
import numpy as np
from scipy.optimize import least_squares
eps0=8.8541878128e-12; q=1.602176634e-19; me=9.1093837015e-31; kB=8.617333262e-5; A0=1.20173e6
A=2.42e-5; p=1.954e-4; r=1.5e-5; fgeo=2*r/p
import os, sys
HERE=os.path.dirname(os.path.abspath(__file__))
DATA=os.path.join(HERE,'..','reference_data','ecc83')
pl=np.genfromtxt(os.path.join(DATA,'plate_characteristics_ge.csv'),delimiter=',',names=True)
tf=np.genfromtxt(os.path.join(DATA,'transfer_characteristics_ge.csv'),delimiter=',',names=True)
def sig(x): return 0.5*(1+np.tanh(0.5*x))
def model(Va,Vg,dcg,mu,Vc,n=1.5,T=1050.,W=1.31,lam=3.99e-4,use_grid=True):
    P=(4/9)*eps0*np.sqrt(2*q/me)*A/dcg**2
    veff=Vg+Vc+Va/mu; s=1.5*kB*T; x=veff/s
    Vs=s*np.where(x>0,x+np.log1p(np.exp(-np.abs(x))),np.log1p(np.exp(x)))
    Icl=P*Vs**n
    Isat=lam*A0*T*T*np.exp(-W/(kB*T))*A
    r_=Icl/Isat; I=Icl*(1+r_**4)**(-0.25)
    if use_grid: I=I*(1-fgeo*sig((Vg+Vc)/0.1))
    return I*1e3   
Va,Vg,Id=pl['va_V'],pl['vg_V'],pl['ia_A']*1e3
sg=lambda I: np.sqrt(0.006**2+(0.01*I)**2)
def run(label,fun,x0s,lo,hi):
    best=None
    for x0 in x0s:
        try: s=least_squares(fun,x0,bounds=(lo,hi),x_scale=np.maximum(abs(np.array(x0)),1e-3))
        except Exception as e: continue
        if best is None or s.cost<best.cost: best=s
    return best
def report(label,s,pars,predict):
    res=(predict(Va,Vg,s.x)-Id)
    rel=res/np.maximum(Id,0.05)
    print("\n%s\n  параметры: %s"%(label,", ".join("%s=%.5g"%(n,v) for n,v in zip(pars,s.x))))
    print("  chi2/N = %.1f  | RMS отн. = %.1f%%  | max отн. = %.1f%% (точки с Ia>0.05 мА)"%(2*s.cost/len(Id),100*np.sqrt(np.mean(rel**2)),100*abs(rel).max()))
    
    pt=predict(tf['va_V'],tf['vg_V'],s.x); it=tf['ia_A']*1e3
    relt=(pt-it)/np.maximum(it,0.05)
    print("  контроль (передаточные, %d точек): RMS отн. = %.1f%%, max = %.1f%%"%(len(it),100*np.sqrt(np.mean(relt**2)),100*abs(relt).max()))
    for v,g,ia in ((100,-1,0.5),(250,-2,1.2)):
        print("  точка даташита Va=%d Vg=%g: модель %.3f мА, даташит %.2f мА (%+.1f%%)"%(v,g,predict(np.array([v]),np.array([g]),s.x)[0],ia,(predict(np.array([v]),np.array([g]),s.x)[0]/ia-1)*100))
    return res

def mu_geom(dga): return 2*np.pi*dga/(p*np.log(p/(2*np.pi*r)))
predA=lambda va,vg,x: model(va,vg,x[0],mu_geom(x[1]),x[2])
fA=lambda x:(predA(Va,Vg,x)-Id)/sg(Id)
sA=run("A",fA,[[1.3e-4,2e-3,.5],[2e-4,1.5e-3,.3],[1e-4,2.5e-3,.8]],[5e-5,1.3e-3,0.],[2.5e-4,2.8e-3,1.])
report("A) d_кс, d_са, Vc (mu из геометрии, показатель 3/2)",sA,["d_cg,м","d_ga,м","Vc,В"],predA)
print("  mu из геометрии при найденном d_ga = %.1f"%mu_geom(sA.x[1]))

predB=lambda va,vg,x: model(va,vg,x[0],x[1],x[2])
fB=lambda x:(predB(Va,Vg,x)-Id)/sg(Id)
sB=run("B",fB,[[1.3e-4,100,.5],[2e-4,95,.3],[1e-4,105,.8]],[5e-5,50,0.],[3e-4,200,1.])
report("B) d_кс, mu, Vc (mu свободный, показатель 3/2)",sB,["d_cg,м","mu","Vc,В"],predB)

predC=lambda va,vg,x: model(va,vg,x[0],x[1],x[2],n=x[3])
fC=lambda x:(predC(Va,Vg,x)-Id)/sg(Id)
sC=run("C",fC,[[1.3e-4,100,.5,1.5],[2e-4,95,.3,1.4]],[5e-5,50,0.,1.0],[3e-4,200,1.,2.0])
report("C) то же + показатель степени n (диагностика ограничения закона 3/2)",sC,["d_cg,м","mu","Vc,В","n"],predC)

x=sB.x
for lab,kw in (("T=1000",dict(T=1000.)),("T=1250",dict(T=1250.)),("W=1.0",dict(W=1.0)),("W=1.6",dict(W=1.6))):
    I2=model(Va,Vg,x[0],x[1],x[2],**kw); I1=model(Va,Vg,x[0],x[1],x[2])
    print("  чувствительность: %s: макс. изменение Ia = %.1f%% (от базового)"%(lab,100*np.max(abs(I2-I1)/np.maximum(I1,0.05))))
