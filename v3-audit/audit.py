"""V3, 2026-12-30. SI except labeled output. Python 3.9+, no dependencies.
python audit.py [directory containing V2 fill.csv and fill.svg]
Never imports or edits V2. Calculations only, no measured data.
"""
import csv, sys, hashlib
from pathlib import Path
from math import pi, log, sqrt, sin, asin, radians, degrees
if not __debug__:
    raise RuntimeError("Run without -O")
out=Path(__file__).resolve().parent
R,b,r,g,rho,solid,B,alpha=.025,.023,.010,9.81,960.,7800.,.001,radians(4)
x=r/b
rc=r/(1-x)
k=(1+x)/(1-x)
dm=4*pi*r**3*(solid-rho)/3
def mass(f):
    return .012+4*pi*(solid*r**3+rho*f*(b**3-r**3))/3
def state(eta=30.,h=1e-5,f=1.,q=0.):
    d=b-r-h
    C=2*pi*eta*rc*log(r/h)
    # Force conjugate to W vanishes. Evaluate dissipation directly.
    z=(1-.6*k)/1.6
    lam=C*((1-z)**2+.6*(k+z)**2)*d*d
    assert abs(lam/(3*pi*eta*r*d*d*log(r/h)/(1-x)**3)-1)<1e-13
    assert abs(.6*(k+1)**2*C*d*d/lam-1.6)<1e-13
    w=mass(f)*g*R*sin(alpha)/(B+lam*(1+q))
    V=d*w
    W=z*V
    F=-C*((V-W)+.6*k*(k*V+W))
    assert abs(F*d+lam*w)<1e-14 and F*V<0
    peak=1.2*eta*abs(k*V+W)*sqrt(2*rc*h/3)/(4*h/3)**2
    return (w,lam,d,1000*R*w,2*rho*r*V/eta,rho*b*w*h/eta,
            rho*b*b*w/eta,peak/1000,F)
def cap(f,q):
    w,L,d,v,*_=state(f=f,q=q)
    # Volume from integrating circular sections, inverse via sin(3a).
    p=x**3+(1-x**3)*f
    H=b*(1+2*sin(asin(2*p-1)/3))
    Kf=rho*g*pi*(b*b-(H-b)**2)**2/4
    a=L*w/(dm*g*d)
    c=q*L*w/Kf
    if max(a,c)>1: return 'sine',H,None
    # cos(beta-gamma), without computing angles
    clearance=H-b+d*(sqrt((1-a*a)*(1-c*c))+a*c)-r
    return ('ok' if clearance>=0 else 'exposed'),H,(v if clearance>=0 else None)
def edge(q,lower):
    left,right=(.1,.6) if lower else (.6,.99999999)
    for i in range(50):
        mid=(left+right)/2
        if (cap(mid,q)[0]=='ok')==lower: right=mid
        else: left=mid
    return (left+right)/2
def pressure():
    w,L,d,v,_,_,_,peak,_=state()
    h=1e-5
    ell=sqrt(2*rc*h)
    a=peak*16*sqrt(3)/9
    beta=asin(L*w/(dm*g*d))
    D=dm*g*sqrt(1-sin(beta)**2)/(2*pi*rc*h)/1000
    t=(2*D+sqrt(4*D*D+3*a*a))/(3*a)
    reduced=(a*t-D)/(1+t*t)**2
    print('ell_mm, D_kPa, t, reduced_kPa',1000*ell,D,t,reduced)
    print('zero absolute screen deg, peak at 2 deg kPa',
          degrees(asin(101.325*sin(alpha)/peak)),peak*sin(radians(2))/sin(alpha))
    # Along the axis, negative X is the low-pressure side. Reference 101.325 kPa.
    # Numerical scan is separate from the analytic extremum.
    xs=[i/1000 for i in range(-3000,3001)]
    series=[[(a*u*scale+offset)/(1+u*u)**2 for u in xs]
            for scale,offset in [(1,0),(sin(radians(2))/sin(alpha),0),(1,D)]]
    assert abs(min(series[0])+peak)<.001 and abs(min(series[2])+reduced)<.001
    def X(u):return 90+(u+3)*135
    def Y(p):return 405-p*.85
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="960" height="670" viewBox="0 0 960 670" font-family="Arial,sans-serif" fill="#152b41">',
         '<rect width="960" height="670" fill="white"/>']
    def label(x,y,s,size=16):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}">{s}</text>')
    label(30,34,'Давление в зазоре вдоль направления движения',25)
    label(30,62,'Расчёт V3   /   h = 10 мкм, η = 30 Па·с   /   отклонение от фона, кПа',17)
    for p in range(-150,351,50):
        y=Y(p)
        if p>300:continue
        svg.append(f'<path d="M90 {y}H900" stroke="#d4dee8"/>')
        label(40,y+5,str(p))
    for i in range(-3,4):
        xx=X(i)
        svg.append(f'<path d="M{xx} 115V570" stroke="#d4dee8"/>')
        label(xx-6,591,str(i))
    svg.append(f'<path d="M90 {Y(-101.325)}H900" stroke="#a01a31" stroke-dasharray="6 5"/>')
    label(650,480,'−101,325 кПа при фоне 1 атм',15)
    for j,(color,name) in enumerate([('#c4492e','4°, зазор постоянен'),('#006c75','2°, зазор постоянен'),('#5146a3','4°, зазор уменьшается')]):
        pts=' '.join(f'{X(u):.2f},{Y(p):.2f}' for u,p in zip(xs[::20],series[j][::20]))
        svg.append(f'<polyline points="{pts}" fill="none" stroke="{color}" stroke-width="3"/>')
        xx=85+275*j
        svg.append(f'<path d="M{xx} 94h32" stroke="{color}" stroke-width="4"/>')
        label(xx+42,99,name,16)
    label(310,623,'X / √(2R* h)     •     единица оси равна 0,595 мм',17)
    label(90,653,'Ниже пунктирной линии модель требует растяжения жидкости. Это не наблюдение пузырьков.',15)
    (out/'pressure.svg').write_bytes(('\n'.join(svg+['</svg>'])+'\n').encode())
def run():
    pressure()
    target=Path(sys.argv[1]) if len(sys.argv)>1 else out.parent/'calculation'
    labels='eta_Pa_s h_um v_mm_s Re_core Re_gap_wall Re_cavity p_peak_kPa F_V_N'.split()
    with (out/'regimes.csv').open('w',encoding='utf8',newline='') as fp:
        wr=csv.writer(fp,lineterminator='\n')
        wr.writerow(labels)
        for eta,h in [(60,10),(30,10),(15,10),(3,10),(.96,10),(30,3),(30,1)]:
            row=[eta,h,*state(eta,h*1e-6)[3:]]
            wr.writerow(['%.10g'%a for a in row])
    print('q, f_min, f_max (limit), v(.50), v(.80) in mm/s')
    for q in (0.,.4,1.):
        print(q,edge(q,True),edge(q,False) if q else 1.,*(cap(f,q)[2] for f in (.5,.8)))
    # Midpoint quadrature for 2*integral_0^infty u/(1+u)^3 du.
    # u=s^2/(2*rc*h), transformed by u=t/(1-t)^2.
    def integral(n):
        def fn(t):
            u=t/(1-t)**2
            return 2*u/(1+u)**3*(1+t)/(1-t)**3
        return sum(fn((i+.5)/n) for i in range(n))/n
    errors=[abs(integral(n)-1) for n in (200,400,800)]
    assert errors[2]<1e-6 and 3.9<errors[0]/errors[1]<4.1
    print('normal force errors',errors)
    if not target.is_dir() and len(sys.argv)==1:
        print('V2 comparison skipped. Supply a directory with fill.csv and fill.svg.')
        return
    for name,digest in [('fill.csv','b5b31bc819a69bd7bb229fcce1cc0c6d1d7144e4943b6145a4bbfd1d8092dc02'),
                        ('fill.svg','ad968344a0312fba982f64276f6833630425b28683084dcfaba110c939bca260')]:
        raw=(target/name).read_bytes()
        print(name,'byte match',hashlib.sha256(raw).hexdigest()==digest)
    with (target/'fill.csv').open(encoding='utf-8-sig') as file:
        rows=list(csv.DictReader(file))
    assert len(rows)==270
    err=[]; dh=[]; seen=set()
    for row in rows:
        f,q=float(row['fraction']),float(row['lambda_ratio'])
        seen.add((f,q))
        flag,H,v=cap(f,q)
        assert flag==row['flag'] and (v is None)==(not row['speed_mm_s'])
        dh.append(abs(H*1000-float(row['H_mm'])))
        if v is not None:err.append(abs(v-float(row['speed_mm_s'])))
    assert seen=={(i/100,q) for i in range(10,100) for q in (0,.4,1)}
    assert max(err)<1e-11 and max(dh)<1e-10
    print('rows, plotted, max delta speed (mm/s), H (mm)',len(rows),len(err),max(err),max(dh))
if __name__=='__main__':run()
