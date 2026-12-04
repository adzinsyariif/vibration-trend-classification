import os
from json import loads,dumps
from math import log,exp,sqrt
SR="sustained_rise";SS="step_stable";SP="spike_recovery";NC="no_change";ID="insufficient_data"
def M(x):
 s=sorted(x);n=len(s);return s[n//2]if n%2 else(s[n//2-1]+s[n//2])/2
def D(x,m):return 1.4826*M([abs(v-m)for v in x])if x else 0
def det(T,Y):
 m=len(T)
 if m<13 or T[-1]-T[0]<24:return None
 nb=min(28,max(10,m//3))if m>=30 else m;z=(m+nb-1)//nb;t=[];y=[];w=[];f=[];l=[]
 for a in range(0,m,z):
  b=min(m,a+z);t.append(M(T[a:b]));y.append(M(Y[a:b]));w.append(b-a);f.append(a);l.append(b-1)
 nb=len(t)
 if nb<6:return None
 P=[[0.]*(nb+1)for _ in range(6)]
 for i in range(nb):
  W=w[i];v=(W,W*y[i],W*y[i]*y[i],W*t[i],W*t[i]*t[i],W*t[i]*y[i])
  for k in range(6):P[k][i+1]=P[k][i]+v[k]
 def sg(a,b):return[P[k][b]-P[k][a]for k in range(6)]
 def sc(a,b):
  W,wy,wy2,_,_,_=sg(a,b);return max(0,wy2-wy*wy/W)if W>0 else 0.
 def sl(a,b):
  W,wy,wy2,wt,wt2,wty=sg(a,b)
  if W<=0:return 0.,0.
  d=W*wt2-wt*wt
  if d<=1e-12:return max(0,wy2-wy*wy/W),0.
  q=(W*wty-wt*wy)/d;r=(wy-q*wt)/W;return max(0,wy2-r*wy-q*wty),q
 def lv(a,b):return M(y[a:b])
 df=[abs(y[i+1]-y[i])for i in range(nb-1)];th=max(.14,2.5*1.4826*M(df)/sqrt(2))if df else .14;s0=sc(0,nb)
 pre=lambda s:P[0][s]>=6 and T[l[s-1]]-T[0]>=10
 post=lambda s:P[0][nb]-P[0][s]>=7 and T[-1]-T[f[s]]>=14
 bs=br=bk=None
 for s in range(1,nb):
  if not(pre(s)and post(s)):continue
  e=sc(0,s)+sc(s,nb)
  if bs is None or e<bs[0]:bs=(e,s)
  q=sl(s,nb);e=sc(0,s)+q[0]
  if br is None or e<br[0]:br=(e,s,q[1])
 for s1 in range(1,nb):
  if not pre(s1):continue
  for s2 in range(s1+1,nb):
   if P[0][s2]-P[0][s1]<3 or T[l[s2-1]]-T[f[s1]]<2 or P[0][nb]-P[0][s2]<3:continue
   if P[0][nb]-P[0][s1]<7 or T[-1]-T[f[s1]]<14:continue
   e=sc(0,s1)+sc(s1,s2)+sc(s2,nb)
   if bk is None or e<bk[0]:bk=(e,s1,s2)
 if bk:
  e,s1,s2=bk;E=lv(0,s1);d=lv(s1,s2)-E
  if d>th and lv(s2,nb)-E<.5*d and e<.92*s0:
   ot=[x[0]for x in(bs,br)if x]
   if not ot or e<=1.05*min(ot):
    gp=[T[i+1]-T[i]for i in range(m-1)];mg=M(gp)if gp else 0;fm=f[s1];lm=l[s2-1]
    gb=T[fm]-T[fm-1]if fm>0 else 0;mv=Y[fm:lm+1]
    tr=gb>max(4.,4*mg)and Y[fm]>=max(mv)-.1 and M(mv[-2:])<M(mv[:2])-.2 and T[lm]-T[fm]<7
    if not tr:return SP,.5*(T[l[s1-1]]+T[fm]),E,d
 so=ro=False;ds=dr=ra=es=er=0.
 if bs:es=lv(0,bs[1]);ds=lv(bs[1],nb)-es;so=ds>th and bs[0]<.92*s0
 if br:
  _,s,q=br;er=lv(0,s);ll=lv(max(s,nb-3),nb);dr=ll-er;ra=ll-lv(s,min(nb,s+3))
  ro=q>0 and dr>th and ra>max(.14,.3*dr)and br[0]<.92*s0
 if ro and(not so or br[0]<.99*bs[0]):s=br[1];return SR,.5*(T[l[s-1]]+T[f[s]]),er,dr
 if so:s=bs[1];return SS,.5*(T[l[s-1]]+T[f[s]]),es,ds
 if ro:s=br[1];return SR,.5*(T[l[s-1]]+T[f[s]]),er,dr
 return None
def ref(T,Y,ap,lab,bl,dl):
 m=len(T);pre=[y for t,y in zip(T,Y)if t<ap]
 if len(pre)>=6:E=M(pre);sg=D(pre,E)
 else:E,sg=bl,.1
 band=E+max(.15,1.5*sg)
 if dl>0:band=min(band,E+.6*dl)
 R=[M([Y[j]for j in range(i,min(m,i+5))if T[j]-T[i]<=10])for i in range(m)]
 bk=35 if lab==SR else 20;f=None
 for i in range(m):
  if T[i]<ap-bk or T[i]>ap+30 or R[i]<=band:continue
  ok=all(R[j]>band for j in range(i,min(m,i+3)))if lab==SP else(sum(1 for r in R[i:]if r>band)>=.9*len(R[i:])and all(r>band for r in R[-3:]))
  if ok:f=i;break
 if f is None:return ap
 k=f
 if lab==SS:
  lt=E+max(.1,1.2*sg);c=0
  while k>1 and c<12 and T[f]-T[k-1]<=8:
   if M(Y[max(0,k-5):k])<=lt:break
   k-=1;c+=1
  while k<m-1 and M(Y[k:k+2])<=lt:k+=1
 elif lab==SR:
  lt=E+max(.05,.6*sg);c=0
  B=lambda i:M(Y[max(0,i-8):i+1])
  while k>1 and c<20 and T[f]-T[k-1]<=12 and B(k-1)>lt and B(k-1)<B(k)-.01:k-=1;c+=1
 if k<=0:return T[0]
 on=.5*(T[k-1]+T[k])
 if lab==SR:
  ft=T[f];xs=[t for t in T if ft<=t<=ft+25];ys=[y for t,y in zip(T,Y)if ft<=t<=ft+25]
  if len(xs)>=5 and xs[-1]-xs[0]>=10:
   mx=sum(xs)/len(xs);my=sum(ys)/len(ys);dn=sum((x-mx)**2 for x in xs)
   if dn>0:
    q=sum((x-mx)*(y-my)for x,y in zip(xs,ys))/dn
    if .003<q<=.03:
     tc=(E-(my-q*mx))/q
     if ft-10<=tc<on:on=max(tc,on-4)
 return on
def rc(AT,T,Y):
 m=len(T)
 if m<20:return False
 bv=Y[:-8]if m>16 else Y[:m//2];E=M(bv);dl=max(.3,4*D(bv,E));k=0
 for j in range(m-1,-1,-1):
  if Y[j]>E+dl:k+=1
  else:break
 if k<2 or k>5:return False
 ft=T[m-k];pt=[t for t in AT if t<ft]
 if not pt or AT[-1]-.5*(pt[-1]+ft)>=7:return False
 suf=Y[m-k:];em=M(suf);ea=Y[:m-k]
 if any(M(ea[j:j+3])>=em-.15 for j in range(len(ea)-2)):return False
 return not(suf[-1]<suf[0]-.2 and suf[-1]<=E+1.2*dl)
def cls(ts,vs):
 n=len(ts)
 if n==0 or len(vs)!=n:return ID,None
 L=[log(v)if v>0 else-30 for v in vs]
 o=sorted(range(n),key=lambda i:L[i]);S=[L[i]for i in o];ix=list(range(n))
 if n>=2:
  g=[S[j+1]-S[j]for j in range(n-1)];j=max(range(n-1),key=lambda k:g[k])
  a=exp(M(S[:j+1]));b=exp(M(S[j+1:]))
  if a>0 and n-j-1>=4 and((a<=.2 and b/a>=3 and g[j]>=.3)or(g[j]>=1.4 and b/a>=12)):
   kk=set(o[j+1:]);ix=[i for i in range(n)if i in kk]
 AT=[ts[i]for i in ix];AY=[L[i]for i in ix]
 if len(AT)<15 or AT[-1]-AT[0]<14:return ID,None
 G={j for j in range(1,len(AY)-1)if abs(AY[j]-AY[j-1])>.7 and abs(AY[j]-AY[j+1])>.7 and abs(AY[j-1]-AY[j+1])<.35}
 T=[t for j,t in enumerate(AT)if j not in G];Y=[y for j,y in enumerate(AY)if j not in G]
 if len(T)<13:T,Y=AT,AY
 ch=det(T,Y)
 if ch:
  lab,ap,bl,dl=ch;on=min(max(ref(T,Y,ap,lab,bl,dl),ts[0]),ts[-1])
  pt=[t for t in T if t<on];qt=[t for t in T if t>=on]
  if len(pt)>=6 and pt[-1]-pt[0]>=9 and len(qt)>=7 and qt[-1]-qt[0]>=12:return lab,round(on,6)
 if rc(AT,T,Y):return ID,None
 return NC,None
def main():
 d=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
 try:names=os.listdir(d)
 except OSError:return
 os.makedirs(o,exist_ok=True);J=os.path.join
 for nm in names:
  if not nm.endswith(".in"):continue
  try:
   D=loads(open(J(d,nm),encoding="utf-8").read())
   lab,on=cls([float(x)for x in D["timestamps"]],[float(x)for x in D["values"]])
  except Exception:lab,on=ID,None
  open(J(o,nm[:-3]+".out"),"w",encoding="utf-8").write(dumps({"label":lab,"onset_time":on})+"\n")
if __name__=="__main__":main()
