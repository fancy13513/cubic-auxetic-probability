import numpy as np, csv
import matplotlib.pyplot as plt
from itertools import product
from math import pi,sqrt,log
from scipy.special import roots_legendre
# Integer quaternion numerators, common denominator d
count=zero=top=0
for a,b,c,e in product(range(-4,5),repeat=4):
 d=a*a+b*b+c*c+e*e
 if not d: continue
 n=[d-2*(c*c+e*e),2*(b*c+a*e),2*(b*e-a*c)]
 m=[2*(b*c-a*e),d-2*(b*b+e*e),2*(c*e+a*b)]
 dot=lambda x,y:sum(i*j for i,j in zip(x,y))
 assert dot(n,n)==dot(m,m)==d*d and dot(n,m)==0
 p=[i*j for i,j in zip(n,m)]
 D=dot(p,p)
 assert 2*D==(p[0]-p[1])**2+3*p[2]**2 and 2*D<=d**4
 # unit stress numerator with s11=1, s12=1/8,s44=15/4
 strain=sum(m[i]**2*(d*d+7*n[i]**2) for i in range(3))+30*sum(p[i]*p[j] for i in range(3) for j in range(i))
 assert strain==d**4-8*D
 count+=1;zero+=D==0;top+=2*D==d**4
assert zero and top==0
from fractions import Fraction as F
assert 2*F(1,2)**2==F(1,2)
print(count,zero,top)
# Uniform third row; integrate remaining rotation exactly
def prob(t,N):
 z,w=roots_legendre(N); z=(z+1)/2;w=w/2
 h=sqrt(2*t/3)
 cuts=[0,sqrt(h),1/sqrt(2),1.]
 # xy=h intersects circle
 lo=h/sqrt((1+sqrt(1-4*h*h))/2)
 cuts=sorted([0,pi/2,pi/4,np.arcsin(sqrt(h)),np.arccos(lo)]+[pi/2-2.**(-j) for j in range(1,25) if 2.**(-j)>lo]+[2.**(-j) for j in range(1,15) if 2.**(-j)>sqrt(h)])
 total=0.
 for l,r in zip(cuts,cuts[1:]):
  x=(l+(r-l)*z)[:,None]
  s=np.cos(x); x=np.sin(x)
  B=np.arcsin(np.minimum(1,np.minimum(x,h/x)/s))
  y=s*np.sin(z*B)
  q=np.sqrt(np.maximum(0,2*t-3*(x*y)**2)/(s*s*(1-y*y)))
  total+=(r-l)*(w@((2/pi*np.arcsin(np.minimum(q,1))*B*s)@w))
 return 4/pi*total
# independent direct Haar quaternion control
from scipy.spatial.transform import Rotation
R=Rotation.random(400000,random_state=10).as_matrix()
D=((R[:,:,0]*R[:,:,1])**2).sum(1)
assert abs(D.mean()-.2)<.001
rows=[]
for k in range(2,13):
 t=10.**-k
 p,q=[prob(t,n) for n in (160,480)]
 if k==2:
  print('direct',np.mean(D<t),'quadrature',q)
  assert abs(np.mean(D<t)-q)<.0015
 rows.append([k,p,q,q/t,q/(t*log(1/t)),(q/t-rows[-1][3])/log(10) if rows else 0])
with open('tail.csv','w') as f:
 w=csv.writer(f);w.writerow(['minus_log10_t','P160','P480','P_over_t','ratio','slope']);w.writerows(rows)
print(rows[-1])
assert abs(rows[-1][-1]-sqrt(3)/pi)<.002
fig,ax=plt.subplots(figsize=(6,2.65),layout='constrained')
a=np.array(rows)
ax.plot(a[:,0],a[:,4],'o-',label='Raw ratio',color='#125785')
ax.plot(a[1:,0],a[1:,5],'s-',label='Decade slope',color='#b34118')
ax.axhline(sqrt(3)/pi,ls='--',color='black',label='Limit')
ax.set(xlabel=r'$-\log_{10} t$',ylabel='Coefficient')
ax.legend(frameon=False);fig.savefig('tail.png',dpi=180)
