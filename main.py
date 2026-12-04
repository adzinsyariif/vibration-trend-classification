import json,math,os,sys
def M(x):
 s=sorted(x);n=len(s)
 return 0. if n==0 else s[n//2] if n%2 else .5*(s[n//2-1]+s[n//2])
def SG(x,m):return 1.4826*M([abs(v-m)for v in x])if x else 0.
def act(L):
 n=len(L);o=sorted(range(n),key=lambda i:L[i]);S=[L[i]for i in o]
 def ev(p,g):
  if p<1 or p>=n-1:return None
  lo,hi=S[:p+1],S[p+1:];a,b=math.exp(M(lo)),math.exp(M(hi))
  if a<=0 or len(hi)/n<.3:return None
  r=b/a
  return p if(a<=.15 and r>=3.5 and g>=.35)or(g>=1.5 and r>=15)else None
 gp=[S[j+1]-S[j]for j in range(n-1)];bp=max(range(n-1),key=lambda j:gp[j])if n>1 else-1
 c=ev(bp,gp[bp])if bp>=0 else None
 if c is None:
  p=-1
  for j,v in enumerate(S):
   if v<=math.log(.2):p=j
   else:break
  if 0<=p<n-1:c=ev(p,S[p+1]-S[p])
 if c is None:return list(range(n))
 k=set(o[c+1:]);return[i for i in range(n)if i in k]
def glt(y):return{j for j in range(1,len(y)-1)if abs(y[j]-y[j-1])>.7 and abs(y[j]-y[j+1])>.7 and abs(y[j-1]-y[j+1])<.35}
class B:
 def __init__(s,T,Y):
  m=len(T);nb=min(100,max(12,m//3))if m>=36 else m;z=(m+nb-1)//nb
  s.t=[];s.y=[];s.w=[];s.f=[];s.l=[]
  for a in range(0,m,z):
   b=min(m,a+z);s.t.append(M(T[a:b]));s.y.append(M(Y[a:b]));s.w.append(b-a);s.f.append(a);s.l.append(b-1)
  s.n=len(s.t);s.p=[[0.]*(s.n+1)for _ in range(6)]
  for i in range(s.n):
   w=float(s.w[i]);t,y=s.t[i],s.y[i];v=(w,w*y,w*y*y,w*t,w*t*t,w*t*y)
   for k in range(6):s.p[k][i+1]=s.p[k][i]+v[k]
 def sg(s,a,b):return[s.p[k][b]-s.p[k][a]for k in range(6)]
 def sc(s,a,b):
  w,wy,wy2,_,_,_=s.sg(a,b);return max(0.,wy2-wy*wy/w)if w>0 else 0.
 def sl(s,a,b):
  w,wy,wy2,wt,wt2,wty=s.sg(a,b)
  if w<=0:return 0.,0.,0.
  d=w*wt2-wt*wt
  if d<=1e-12:return max(0.,wy2-wy*wy/w),wy/w,0.
  q=(w*wty-wt*wy)/d;r=(wy-q*wt)/w;return max(0.,wy2-r*wy-q*wty),r,q
 def lv(s,a,b):return M(s.y[a:b])if b>a else 0.
def det(T,Y):
 m=len(T)
 if m<13 or T[-1]-T[0]<24:return None
 b=B(T,Y);nb=b.n
 if nb<6:return None
 df=[abs(b.y[i+1]-b.y[i])for i in range(nb-1)];sb=1.4826*M(df)/math.sqrt(2)if df else 0.;th=max(.14,2.5*sb);s0=b.sc(0,nb)
 pre=lambda s:b.p[0][s]>=6 and T[b.l[s-1]]-T[0]>=10
 post=lambda s:b.p[0][nb]-b.p[0][s]>=7 and T[-1]-T[b.f[s]]>=14
 bs=br=None
 for s in range(1,nb):
  if not(pre(s)and post(s)):continue
  e=b.sc(0,s)+b.sc(s,nb)
  if bs is None or e<bs[0]:bs=(e,s)
  q=b.sl(s,nb);e=b.sc(0,s)+q[0]
  if br is None or e<br[0]:br=(e,s,q[1],q[2])
 bk=None
 for s1 in range(1,nb):
  if not pre(s1):continue
  for s2 in range(s1+1,nb):
   if b.p[0][s2]-b.p[0][s1]<3 or T[b.l[s2-1]]-T[b.f[s1]]<2 or b.p[0][nb]-b.p[0][s2]<3:continue
   if b.p[0][nb]-b.p[0][s1]<7 or T[-1]-T[b.f[s1]]<14:continue
   e=b.sc(0,s1)+b.sc(s1,s2)+b.sc(s2,nb)
   if bk is None or e<bk[0]:bk=(e,s1,s2)
 if bk:
  e,s1,s2=bk;E=b.lv(0,s1);mid=b.lv(s1,s2);late=b.lv(s2,nb);d=mid-E
  if d>th and late-E<.5*d and e<.92*s0:
   ot=[x[0]for x in(bs,br)if x]
   if not ot or e<=1.05*min(ot):
    gp=[T[i+1]-T[i]for i in range(m-1)];mg=M(gp)if gp else 0.;fm=b.f[s1];lm=b.l[s2-1];gb=T[fm]-T[fm-1]if fm>0 else 0.;ms=T[lm]-T[fm];mv=Y[fm:lm+1]
    tr=gb>max(4.,4*mg)and Y[fm]>=max(mv)-.1 and M(mv[-2:])<M(mv[:2])-.2 and ms<7
    if not tr:return"spike_recovery",.5*(T[b.l[s1-1]]+T[fm]),E,d
 so=ro=False;ds=dr=ra=es=er=0.
 if bs:es=b.lv(0,bs[1]);ds=b.lv(bs[1],nb)-es;so=ds>th and bs[0]<.92*s0
 if br:
  _,s,_,q=br;er=b.lv(0,s);ll=b.lv(max(s,nb-3),nb);ep=b.lv(s,min(nb,s+3));dr=ll-er;ra=ll-ep;ro=q>0 and dr>th and ra>max(.14,.3*dr)and br[0]<.92*s0
 if ro and(not so or br[0]<.99*bs[0]):s=br[1];return"sustained_rise",.5*(T[b.l[s-1]]+T[b.f[s]]),er,dr
 if so:s=bs[1];return"step_stable",.5*(T[b.l[s-1]]+T[b.f[s]]),es,ds
 if ro:s=br[1];return"sustained_rise",.5*(T[b.l[s-1]]+T[b.f[s]]),er,dr
 return None
def ref(T,Y,ap,lab,bl,dl):
 m=len(T);pre=[y for t,y in zip(T,Y)if t<ap]
 if len(pre)>=6:E=M(pre);sg=SG(pre,E)
 else:E,sg=bl,.1
 band=E+max(.15,1.5*sg)
 if dl>0:band=min(band,E+.6*dl)
 R=[]
 for i in range(m):
  seg=[Y[j]for j in range(i,min(m,i+5))if T[j]-T[i]<=10];R.append(M(seg)if seg else Y[-1])
 f=None
 for i in range(m):
  if T[i]<ap-20 or T[i]>ap+30 or R[i]<=band:continue
  ok=all(R[j]>band for j in range(i,min(m,i+3)))if lab=="spike_recovery"else(sum(1 for r in R[i:]if r>band)>=.9*len(R[i:])and all(r>band for r in R[-3:]))
  if ok:f=i;break
 if f is None:return ap
 k=f
 if lab=="step_stable":
  lt=E+max(.1,1.2*sg);c=0
  while k>1 and c<12 and T[f]-T[k-1]<=8:
   if M(Y[max(0,k-5):k])<=lt:break
   k-=1;c+=1
 elif lab=="sustained_rise":
  lt=E+max(.05,.6*sg);bk=lambda i:M(Y[max(0,i-8):i+1]);c=0
  while k>1 and c<20 and T[f]-T[k-1]<=12 and bk(k-1)>lt and bk(k-1)<bk(k)-.01:k-=1;c+=1
 if k<=0:return T[0]
 on=.5*(T[k-1]+T[k])
 if lab=="sustained_rise":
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
 bv=Y[:-8]if m>16 else Y[:m//2];E=M(bv);sg=SG(bv,E);dl=max(.3,4*sg);k=0
 for j in range(m-1,-1,-1):
  if Y[j]>E+dl:k+=1
  else:break
 if k<2 or k>5:return False
 ft=T[m-k];pt=[t for t in AT if t<ft]
 if not pt or AT[-1]-.5*(pt[-1]+ft)>=7:return False
 suf=Y[m-k:];em=M(suf);ea=Y[:m-k]
 for j in range(len(ea)-2):
  if M(ea[j:j+3])>=em-.15:return False
 return not(suf[-1]<suf[0]-.2 and suf[-1]<=E+1.2*dl)
def cls(ts,vs):
 n=len(ts)
 if n==0 or len(vs)!=n:return"insufficient_data",None
 L=[math.log(v)if v>0 else-30. for v in vs];ix=act(L);AT=[ts[i]for i in ix];AY=[L[i]for i in ix]
 if len(AT)<15 or AT[-1]-AT[0]<14:return"insufficient_data",None
 G=glt(AY);T=[t for j,t in enumerate(AT)if j not in G];Y=[y for j,y in enumerate(AY)if j not in G]
 if len(T)<13:T,Y=AT,AY
 ch=det(T,Y)
 if ch:
  lab,ap,bl,dl=ch;on=min(max(ref(T,Y,ap,lab,bl,dl),ts[0]),ts[-1]);pt=[t for t in T if t<on];qt=[t for t in T if t>=on]
  if len(pt)>=6 and(not pt or pt[-1]-pt[0]>=9)and len(qt)>=7 and(not qt or qt[-1]-qt[0]>=12):return lab,round(on,6)
 if rc(AT,T,Y):return"insufficient_data",None
 return"no_change",None
def main():
 d=os.environ.get("MAKEFUN_INPUT_DIR","/input");o=os.environ.get("MAKEFUN_OUTPUT_DIR","/output")
 try:names=sorted(os.listdir(d))
 except OSError:return 0
 os.makedirs(o,exist_ok=True)
 for nm in names:
  if not nm.endswith(".in"):continue
  try:
   with open(os.path.join(d,nm),encoding="utf-8")as fh:D=json.loads(fh.read())
   lab,on=cls([float(x)for x in D["timestamps"]],[float(x)for x in D["values"]])
  except Exception:lab,on="insufficient_data",None
  with open(os.path.join(o,nm[:-3]+".out"),"w",encoding="utf-8")as fh:fh.write(json.dumps({"label":lab,"onset_time":on})+"\n")
 return 0
if __name__=="__main__":sys.exit(main())
