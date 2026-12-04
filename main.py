import os
from json import loads,dumps
from math import log,exp,sqrt
RISE="sustained_rise";STEP="step_stable";SPIKE="spike_recovery";FLAT="no_change";FEW="insufficient_data"
def med(a):
 b=sorted(a);n=len(b)
 return b[n//2]if n&1 else(b[n//2-1]+b[n//2])*.5
def mad(a,c):return 1.4826*med([abs(v-c)for v in a])if a else 0.
def scan(T,Y):
 m=len(T)
 if m<13 or T[-1]-T[0]<24:return None
 nb=min(28,max(10,m//3))if m>=30 else m
 z=(m+nb-1)//nb
 bt=[];by=[];bw=[];fi=[];li=[]
 for a in range(0,m,z):
  b=min(m,a+z);bt.append(med(T[a:b]));by.append(med(Y[a:b]));bw.append(b-a);fi.append(a);li.append(b-1)
 nb=len(bt)
 if nb<6:return None
 P=[[0.]*(nb+1)for _ in range(6)]
 for i in range(nb):
  w=bw[i];row=(w,w*by[i],w*by[i]*by[i],w*bt[i],w*bt[i]*bt[i],w*bt[i]*by[i])
  for k in range(6):P[k][i+1]=P[k][i]+row[k]
 def seg(a,b):return[P[k][b]-P[k][a]for k in range(6)]
 def sc(a,b):
  W,wy,wy2,_,_,_=seg(a,b);return max(0.,wy2-wy*wy/W)if W>0 else 0.
 def sl(a,b):
  W,wy,wy2,wt,wt2,wty=seg(a,b)
  if W<=0:return 0.,0.
  d=W*wt2-wt*wt
  if d<=1e-12:return max(0.,wy2-wy*wy/W),0.
  q=(W*wty-wt*wy)/d;r=(wy-q*wt)/W
  return max(0.,wy2-r*wy-q*wty),q
 def lvl(a,b):return med(by[a:b])
 df=[abs(by[i+1]-by[i])for i in range(nb-1)]
 th=max(.14,2.5*1.4826*med(df)/sqrt(2))if df else .14
 tot=sc(0,nb)
 pre=lambda s:P[0][s]>=6 and T[li[s-1]]-T[0]>=10
 post=lambda s:P[0][nb]-P[0][s]>=7 and T[-1]-T[fi[s]]>=14
 bs=br=bk=None
 for s in range(1,nb):
  if not(pre(s)and post(s)):continue
  e=sc(0,s)+sc(s,nb)
  if bs is None or e<bs[0]:bs=(e,s)
  e2,q=sl(s,nb);e2+=sc(0,s)
  if br is None or e2<br[0]:br=(e2,s,q)
 for s1 in range(1,nb):
  if not pre(s1):continue
  for s2 in range(s1+1,nb):
   if P[0][s2]-P[0][s1]<3 or T[li[s2-1]]-T[fi[s1]]<2 or P[0][nb]-P[0][s2]<3:continue
   if P[0][nb]-P[0][s1]<7 or T[-1]-T[fi[s1]]<14:continue
   e=sc(0,s1)+sc(s1,s2)+sc(s2,nb)
   if bk is None or e<bk[0]:bk=(e,s1,s2)
 if bk:
  e,s1,s2=bk;base=lvl(0,s1);lift=lvl(s1,s2)-base
  if lift>th and lvl(s2,nb)-base<.5*lift and e<.92*tot:
   rv=[x[0]for x in(bs,br)if x]
   if not rv or e<=1.05*min(rv):
    gp=[T[i+1]-T[i]for i in range(m-1)];mg=med(gp)if gp else 0
    a=fi[s1];b=li[s2-1];sg=Y[a:b+1]
    gb=T[a]-T[a-1]if a>0 else 0
    tr=gb>max(4.,4*mg)and Y[a]>=max(sg)-.1 and med(sg[-2:])<med(sg[:2])-.2 and T[b]-T[a]<7
    if not tr:return SPIKE,.5*(T[li[s1-1]]+T[a]),base,lift
 so=ro=False;ds=dr=0.;es=er=0.
 if bs:
  es=lvl(0,bs[1]);ds=lvl(bs[1],nb)-es
  so=ds>th and bs[0]<.92*tot
 if br:
  _,s,q=br;er=lvl(0,s);end=lvl(max(s,nb-3),nb);dr=end-er
  ro=q>0 and dr>th and end-lvl(s,min(nb,s+3))>max(.14,.3*dr)and br[0]<.92*tot
 if ro and(not so or br[0]<.99*bs[0]):
  s=br[1];return RISE,.5*(T[li[s-1]]+T[fi[s]]),er,dr
 if so:
  s=bs[1];return STEP,.5*(T[li[s-1]]+T[fi[s]]),es,ds
 if ro:
  s=br[1];return RISE,.5*(T[li[s-1]]+T[fi[s]]),er,dr
 return None
def refine(T,Y,ap,lab,base,lift):
 m=len(T);pre=[y for t,y in zip(T,Y)if t<ap]
 if len(pre)>=6:E=med(pre);sg=mad(pre,E)
 else:E,sg=base,.1
 band=E+max(.15,1.5*sg)
 if lift>0:band=min(band,E+.6*lift)
 roll=[med([Y[j]for j in range(i,min(m,i+5))if T[j]-T[i]<=10])for i in range(m)]
 back=35 if lab==RISE else 20;f=None
 for i in range(m):
  if T[i]<ap-back or T[i]>ap+30 or roll[i]<=band:continue
  if lab==SPIKE:ok=all(roll[j]>band for j in range(i,min(m,i+3)))
  else:ok=sum(1 for r in roll[i:]if r>band)>=.9*len(roll[i:])and all(r>band for r in roll[-3:])
  if ok:f=i;break
 if f is None:return ap
 k=f
 if lab==STEP:
  low=E+max(.1,1.2*sg);c=0
  while k>1 and c<12 and T[f]-T[k-1]<=8:
   if med(Y[max(0,k-5):k])<=low:break
   k-=1;c+=1
  while k<m-1 and med(Y[k:k+2])<=low:k+=1
 elif lab==RISE:
  low=E+max(.05,.6*sg);c=0
  tr=lambda i:med(Y[max(0,i-8):i+1])
  while k>1 and c<20 and T[f]-T[k-1]<=12 and tr(k-1)>low and tr(k-1)<tr(k)-.01:k-=1;c+=1
 if k<=0:return T[0]
 return .5*(T[k-1]+T[k])
def tail_only(AT,T,Y):
 m=len(T)
 if m<20:return False
 body=Y[:-8]if m>16 else Y[:m//2];E=med(body);dl=max(.3,4*mad(body,E));k=0
 for j in range(m-1,-1,-1):
  if Y[j]>E+dl:k+=1
  else:break
 if k<2 or k>5:return False
 ft=T[m-k];pt=[t for t in AT if t<ft]
 if not pt or AT[-1]-.5*(pt[-1]+ft)>=7:return False
 suf=Y[m-k:];em=med(suf);ea=Y[:m-k]
 if any(med(ea[j:j+3])>=em-.15 for j in range(len(ea)-2)):return False
 return not(suf[-1]<suf[0]-.2 and suf[-1]<=E+1.2*dl)
def classify(ts,vs):
 n=len(ts)
 if n==0 or len(vs)!=n:return FEW,None
 L=[log(v)if v>0 else-30. for v in vs]
 o=sorted(range(n),key=lambda i:L[i]);S=[L[i]for i in o];keep=list(range(n))
 if n>=2:
  gp=[S[j+1]-S[j]for j in range(n-1)];j=max(range(n-1),key=lambda k:gp[k])
  lo=exp(med(S[:j+1]));hi=exp(med(S[j+1:]))
  if lo>0 and n-j-1>=4 and((lo<=.2 and hi/lo>=3 and gp[j]>=.3)or(gp[j]>=1.4 and hi/lo>=12)):
   high=set(o[j+1:]);keep=[i for i in range(n)if i in high]
 AT=[ts[i]for i in keep];AY=[L[i]for i in keep]
 if len(AT)<15 or AT[-1]-AT[0]<14:return FEW,None
 G={j for j in range(1,len(AY)-1)if abs(AY[j]-AY[j-1])>.7 and abs(AY[j]-AY[j+1])>.7 and abs(AY[j-1]-AY[j+1])<.35}
 T=[t for j,t in enumerate(AT)if j not in G];Y=[y for j,y in enumerate(AY)if j not in G]
 if len(T)<13:T,Y=AT,AY
 hit=scan(T,Y)
 if hit:
  lab,ap,base,lift=hit
  on=min(max(refine(T,Y,ap,lab,base,lift),ts[0]),ts[-1])
  B=[t for t in T if t<on];A=[t for t in T if t>=on]
  if len(B)>=6 and B[-1]-B[0]>=9 and len(A)>=7 and A[-1]-A[0]>=12:
   return lab,round(on,6)
 if tail_only(AT,T,Y):return FEW,None
 return FLAT,None
def main():
 din=os.getenv("MAKEFUN_INPUT_DIR","/input");dout=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
 try:names=os.listdir(din)
 except OSError:return
 os.makedirs(dout,exist_ok=True);J=os.path.join
 for nm in names:
  if not nm.endswith(".in"):continue
  try:
   D=loads(open(J(din,nm),encoding="utf-8").read())
   lab,on=classify([float(x)for x in D["timestamps"]],[float(x)for x in D["values"]])
  except Exception:lab,on=FEW,None
  open(J(dout,nm[:-3]+".out"),"w",encoding="utf-8").write(dumps({"label":lab,"onset_time":on})+"\n")
if __name__=="__main__":main()
