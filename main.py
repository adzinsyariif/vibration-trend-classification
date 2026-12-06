import os,json
from math import*
r=range;Z=len;J=os.path.join
A,B,C,D,E="sustained_rise","step_stable","spike_recovery","no_change","insufficient_data"
def M(a):b=sorted(a);n=Z(b);return(b[n//2]+b[n-1>>1])*.5
def N(a,c):return 1.4826*M([abs(v-c)for v in a])
def S(T,Y):
 m=Z(T)
 if m<13 or T[-1]-T[0]<24:return
 nb=min(28,max(10,m//3))if m>=30 else m;z=-(-m//nb);H=[(a,min(m,a+z))for a in r(0,m,z)]
 bt=[M(T[a:b])for a,b in H];by=[M(Y[a:b])for a,b in H];bw=[b-a for a,b in H];fi=[a for a,b in H];li=[b-1 for a,b in H];nb=Z(H)
 P=[[0]*(nb+1)for _ in r(6)]
 for i in r(nb):
  w=bw[i];y=by[i];t=bt[i];x=(w,w*y,w*y*y,w*t,w*t*t,w*t*y)
  for k in r(6):P[k][i+1]=P[k][i]+x[k]
 Q=P[0]
 def g(a,b):return[P[k][b]-P[k][a]for k in r(6)]
 def c(a,b):s=g(a,b);return max(0,s[2]-s[1]*s[1]/s[0])
 def l(a,b):
  s=g(a,b);W=s[0];d=W*s[4]-s[3]*s[3]
  if d<=1e-12:return max(0,s[2]-s[1]*s[1]/W),0
  q=(W*s[5]-s[3]*s[1])/d;u=(s[1]-q*s[3])/W;return max(0,s[2]-u*s[1]-q*s[5]),q
 def v(a,b):return M(by[a:b])
 def o(s):return .5*(T[li[s-1]]+T[fi[s]])
 d=[abs(by[i+1]-by[i])for i in r(nb-1)];h=max(.14,2.5*1.4826*M(d)/sqrt(2));tt=c(0,nb)
 pr=lambda s:Q[s]>=6 and T[li[s-1]]-T[0]>=10
 po=lambda s:Q[nb]-Q[s]>=7 and T[-1]-T[fi[s]]>=14
 bs=br=bk=None
 for s in r(1,nb):
  if pr(s)and po(s):
   e=c(0,s)+c(s,nb);bs=min(bs or(e,s),(e,s));e2,q=l(s,nb);e2+=c(0,s);br=min(br or(e2,s,q),(e2,s,q))
 for s1 in r(1,nb):
  for s2 in r(s1+1,nb):
   if not pr(s1)or Q[s2]-Q[s1]<3 or T[li[s2-1]]-T[fi[s1]]<2 or Q[nb]-Q[s2]<3:continue
   if Q[nb]-Q[s1]<7 or T[-1]-T[fi[s1]]<14:continue
   e=c(0,s1)+c(s1,s2)+c(s2,nb);bk=min(bk or(e,s1,s2),(e,s1,s2))
 if bk:
  e,s1,s2=bk;ba=v(0,s1);lf=v(s1,s2)-ba
  if lf>h and v(s2,nb)-ba<.5*lf and e<.92*tt and(not(bs or br)or e<=1.05*min(x[0]for x in(bs,br)if x)):
   gm=M([T[i+1]-T[i]for i in r(m-1)]);a=fi[s1];b=li[s2-1];sg=Y[a:b+1];gb=T[a]-T[a-1]
   if not(gb>max(4,4*gm)and Y[a]>=max(sg)-.1 and M(sg[-2:])<M(sg[:2])-.2 and T[b]-T[a]<7):return C,o(s1),ba,lf
 so=ro=ds=dr=es=er=0
 if bs:es=v(0,bs[1]);ds=v(bs[1],nb)-es;so=ds>h and bs[0]<.92*tt
 if br:
  _,s,q=br;er=v(0,s);en=v(max(s,nb-3),nb);dr=en-er;ro=q>0 and dr>h and en-v(s,min(nb,s+3))>max(.14,.3*dr)and br[0]<.92*tt
 if ro and(not so or br[0]<.99*bs[0]):return A,o(br[1]),er,dr
 if so:return B,o(bs[1]),es,ds
 if ro:return A,o(br[1]),er,dr
def R(T,Y,ap,lab,ba,lf):
 m=Z(T);p=[y for t,y in zip(T,Y)if t<ap]
 if Z(p)>=6:E=M(p);sg=N(p,E)
 else:E,sg=ba,.1
 d=E+max(.15,1.5*sg)
 if lf>0:d=min(d,E+.6*lf)
 w=[M([Y[j]for j in r(i,min(m,i+5))if T[j]-T[i]<=10])for i in r(m)];e=35 if lab==A else 20;f=None;sc=[0]*(m+1)
 for i in r(m-1,-1,-1):sc[i]=sc[i+1]+(w[i]>d)
 for i in r(m):
  if T[i]<ap-e or T[i]>ap+30 or w[i]<=d:continue
  if all(x>d for x in w[i:i+3])if lab==C else sc[i]>=.9*(m-i)and all(x>d for x in w[-3:]):f=i;break
 if f is None:return ap
 k=f
 if lab==B:
  lo=E+max(.1,1.2*sg);c=0
  while k>1 and c<12 and T[f]-T[k-1]<=8 and M(Y[max(0,k-5):k])>lo:k-=1;c+=1
  while k<m-1 and M(Y[k:k+2])<=lo:k+=1
 elif lab==A:
  lo=E+max(.05,.6*sg);c=0;tr=lambda i:M(Y[max(0,i-8):i+1])
  while k>1 and c<20 and T[f]-T[k-1]<=12 and tr(k-1)>lo and tr(k-1)<tr(k)-.01:k-=1;c+=1
 return T[0]if k<=0 else .5*(T[k-1]+T[k])
def U(a,T,Y):
 m=Z(T)
 if m<20:return 0
 o=Y[:-8];E=M(o);dl=max(.3,4*N(o,E));k=0
 while k<m and Y[-1-k]>E+dl:k+=1
 if k<2 or k>5:return 0
 f=T[m-k];p=[t for t in a if t<f]
 if not p or a[-1]-.5*(p[-1]+f)>=7:return 0
 u=Y[m-k:];w=M(u);e=Y[:m-k]
 if any(M(e[j:j+3])>=w-.15 for j in r(Z(e)-2)):return 0
 return not(u[-1]<u[0]-.2 and u[-1]<=E+1.2*dl)
def K(t,u):
 n=Z(t)
 if n==0 or Z(u)!=n:return E,None
 L=[log(v)if v>0 else-30 for v in u];o=sorted(r(n),key=L.__getitem__);s=[L[i]for i in o];k=list(r(n))
 if n>=2:
  gp=[s[j+1]-s[j]for j in r(n-1)];j=max(r(n-1),key=gp.__getitem__);lo=exp(M(s[:j+1]));hi=exp(M(s[j+1:]));q=hi/lo;g=gp[j]
  if lo>0 and n-j-1>=4 and((lo<=.2 and q>=3 and g>=.3)or(g>=1.4 and q>=12)):k=sorted(o[j+1:])
 a=[t[i]for i in k];b=[L[i]for i in k]
 if Z(a)<15 or a[-1]-a[0]<14:return E,None
 G={j for j in r(1,Z(b)-1)if min(abs(b[j]-b[j-1]),abs(b[j]-b[j+1]))>.7 and abs(b[j-1]-b[j+1])<.35}
 T=[x for j,x in enumerate(a)if j not in G];Y=[y for j,y in enumerate(b)if j not in G]
 if Z(T)<13:T,Y=a,b
 h=S(T,Y)
 if h:
  l,ap,ba,lf=h;w=min(max(R(T,Y,ap,l,ba,lf),t[0]),t[-1]);x=[z for z in T if z<w];y=[z for z in T if z>=w]
  if Z(x)>=6 and x[-1]-x[0]>=9 and Z(y)>=7 and y[-1]-y[0]>=12:return l,round(w,6)
 return(E,None)if U(a,T,Y)else(D,None)
if __name__=="__main__":
 di=os.getenv("MAKEFUN_INPUT_DIR","/input");do=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
 try:ns=os.listdir(di)
 except:ns=[]
 os.makedirs(do,exist_ok=1)
 for nm in[x for x in ns if x[-3:]==".in"]:
  try:
   d=json.loads(open(J(di,nm)).read());lab,on=K([*map(float,d["timestamps"])],[*map(float,d["values"])])
  except:lab,on=E,None
  open(J(do,nm[:-3]+".out"),"w").write(json.dumps({"label":lab,"onset_time":on})+"\n")
