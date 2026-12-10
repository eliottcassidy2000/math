# Erdős #7: the exceptional \(25,25,35\) leaf is pinned to opposite rows

**Proved.** Consider the [seven-extra shallow chart](erdos7_25_35_family_requires_second_25_erdos_20261210.md) with extras \(5,5,7,7,25,25,35\) in a purported distinct odd cover with \(v_3(\mathrm{lcm})\le2\). In the \(2\times4\) grid remaining after the first-power cuts:

* The three mod-25 restrictions are distinct, hit the grid, and all lie in one surviving mod-5 row. In particular the three original moduli \(25,75,225\) all occur.
* The two mod-35 restrictions hit distinct columns of the other row. Thus the first row spans all four columns; the other survives only in the two double columns.
* The primary mod-125 restriction hits the first row and is not swallowed by a mod-25 restriction. The 5-adic row masses after these cuts are exactly \(9/125\) and \(25/125\).

The deeper placement of 49 is **not** determined. Neither the chart nor [Erdős #7](https://conjectures.io/problems/erdos7-erdos-7) is excluded here.

## 1. The eight first-digit charts

Remove three mod-25 labels (primary and two extras) and two mod-35 labels (primary and extra), completing missing or duplicate cuts artificially. An artificial cut only shrinks the domain that a hypothetical cover must cover. Use the same [nested five-component comparison](erdos7_25_35_family_requires_second_25_erdos_20261210.md) but now the two 5-adic row masses are \(A/25,B/25\) with \(A+B=7\). Let \(a,b,d\) denote larger-only, smaller-only, and double columns. Then \(a+b+2d=6\), and the survivor after the remaining smooth primaries is at least
\[
L=\frac{A(a+d)+B(b+d)}{175}
-\frac{\max(a+d,b+d)}{700}-\frac{7}{25\cdot42}
-\left(\frac1{24}-\frac1{35}\right).
\]
The three subtractions bound pure 5-powers starting at 125, pure 7-powers starting at 49, and mixed powers other than the removed 35. The initial comparison weights are \(A,B,A(a+d-1),Bb,B(d-1)\) in units of \(1/175\), with the same modes as in the cited replay.

The exact inequalities rule out every chart except \((A,B,a,b,d)=(5,2,0,2,2)\). If any mod-25 cut were artificial, choose the completion with the three cuts split two-to-one across the rows. If any mod-35 cut were artificial, choose one in the narrower row. Either completion contradicts the sole remaining shape. Thus the asserted first-digit placement holds for actual labels, not just an artificially completed chart.

## 2. Rule out the wide 125 cut

If the pure mod-125 restriction misses, insert an artificial cut in the wide row; if it hits the wide row, use it. If mod 49 misses, complete its cut in a single column; otherwise use the actual cut. Let \(e=1\) when the 49 cut hits a double column, and \(0\) otherwise. The two 5-adic masses are now \(A/125,B/125=(24/125,10/125)\). Align the narrower row's two second-digit branches with two untouched branches in the wider row. Choose the target for 7-compression in a double column untouched by the 49 cut, and the target second 5-digit in a common pristine branch. The comparison weights in units of \(1/6125\) are
\[
7A,\quad 7B,\quad (7-e)A,\quad (13+e)B,\quad (7-e)B,
\]
with modes (restricted \(A\), full-positive), (zero, full-positive), (restricted \(A\), zero), (restricted \(B\), zero), (zero, zero). If \(H\) is the resulting absolute early mass, the smooth lower bound is \(H-(27/49)/500-(34/125)/294-(1/24-1/35)\). This bills all deeper pure powers and unremoved mixed powers.

Both resulting late bounds can be improved by exploiting labels that cannot appear in both rows. There are two complementary regions:
* \(V\): wide-only suffixes in the two double columns, of weights \(7(A-B),(7-e)(A-B)\) and modes (fixed depth 1, full-positive) and (fixed depth 1, zero).
* \(N\): the two narrow-only columns, of total weight \((13+e)B\) and mode (restricted \(B\), zero).

For each late stage \(p\), mark each cofactor \(5dp^j\) with \(j=1,2\) and \(d\) a squarefree product of any subset of \(11,13,17,19,23,29,31,37\) below \(p\). Every marked tag has a fixed original row and is therefore absent on either \(V\) or \(N\). A missing label can be assigned arbitrarily. Use the [complementary-mark compression](erdos7_single_seven_repeat_closed_erdos_20261210.md): the target double column admits every relevant 5-suffix of a source single column and all its marked terms; the pristine second 5-digit is admitted in both rows. Thus when moving a term, the fixed marked baseline at its target is at least that at its source. Monotone convex increments justify the moves without recreating the marked absences. On \(V\) the 5-depth is exactly one after concentration; both regions retain their stated comparison laws.

## 3. Exact cut for the worst allocation of absent labels

At a comparison state let \(C=(D/(p-1)-\delta_p)_+\), where \(D=(1+E_5)(1+E_7)\prod_{11\le r<p}(1+E_r)\), and let \(J\) be its eligible marked tags; eligibility records which previous late depths are positive. If a marked tag with exponent \(j\) is absent and eligible it takes \(p^{-j}\) out of the comparison sum. The saving at the state is the minimum of \(C\) and the sum of those omissions, multiplied by state mass divided by \(1-\delta_p\).

Minimize the combined saving on \(V,N\) **over the same row assignment**. This is a directed source–sink cut:
* Give every tag a vertex. The source side means absent on \(V\), the sink side absent on \(N\).
* For a \(V\) state of weight \(w\), use a state vertex, arcs from eligible tags of capacities \(wp^{-j}\), and an arc to the sink of capacity \(wC\). Choosing the side of the state vertex implements the minimum.
* For an \(N\) state, use an arc from the source of capacity \(wC\), and arcs to eligible tags of capacities \(wp^{-j}\).

The cut is exact for the retained states. A feasible maximum flow therefore lower-bounds the actual saving. If the clip is at least the sum of all eligible coefficients, the state is linear and can be folded into direct arcs. State weights are rounded down and omitted states contribute zero; the underlying base late bound still uses upward moment and tail estimates. For \(e=0\) take only primes through 37; for \(e=1\) take primes through 127. The certified absolute savings exceed .0030236 and .0043110, respectively.

For \(e=0\), the original base late bound is below .084843 and the smooth lower bound exceeds .0838163. For \(e=1\), use default \(\delta_p=.33\) on the previously unlisted primes between 1000 and \(10^5\), so the marked computation through 127 is unchanged. Pay the [third-moment-only remote tail](erdos7_retune_two_late_fibres_erdos_20261210.md) from \(10^5\) to \(10^6\) with \(\delta=.45\), then the same analytic tail with \(\delta=.5,\ell=11,\beta=14.1\). The base late bound is below .0840738 and the smooth lower bound exceeds .0798979. In each case subtracting the exact cut saving gives a strict contradiction. A missing 125 could always be inserted in the wide row, so the actual 125 must hit the narrow row.

## Exact replay

Run in Node.js. The two replays use separate upward base and downward saving budgets. Printed decimals are only for display; all closing inequalities are comparisons of exact integers.

~~~js
const Grid=(()=>{
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,A,B,den5,mix,seeds=[]){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p,mode)=>[den5,mode===2?A:B]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p,mode),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p,mode);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};
const Href=mix.reduce((s,u)=>s+u[0],0n);
const joint=m=>{
 let Q=frac(0n);
 for(const [w,a,b] of mix)Q=add(Q,sc(mul(moment(a,5n,m),moment(b,7n,m)),w));
 return cd(W*Q[0],Href*Q[1]);
};
let V=new Map(),m1=joint(1),m3=joint(3),T=0n;
for(const [c,a,b] of mix)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
 const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),s=W*c*n/(Href*d);
 if(!s)continue;
 const k=(i+1)*(j+1);
 V.set(k,(V.get(k)??0n)+s);
}
for(const pp of [...seeds,...primes.filter(p=>p>=11&&!seeds.includes(p))]){
 const p=BigInt(pp),h=BigInt(table[pp]??(pp<1000?lo:hi)),c=seeds.includes(pp)?BigInt(Math.floor(1000*(pp-2)/pp)):1000n-h,s=p-1n;
 let a1=0n,a3=0n,H=0n;
 for(const [d,w] of V){const z=BigInt(d),v=1000n*z-h*s;a1+=z*w;a3+=z**3n*w;if(v>0n)H+=v*w;}
 if(a1>m1||a3>m3)throw Error("moments");
 const a=cd((m1-a1)*1000n,c*s),z=cd((m3-a3)*4000000000n,27n*c*h*h*s**3n);
 if(!seeds.includes(pp))T+=cd(H,c*s)+(a<z?a:z);
 const den=c*p**BigInt(E+1),weights=[(c*p-1000n)*p**BigInt(E)];
 for(let i=1;i<=E;i++)weights.push(1000n*s*p**BigInt(E-i));
 const N=new Map(),Eeff=Math.min(E, weights.findLastIndex(w=>w*W>=den));
 for(const [d,w] of V)for(let j=0;j<=Eeff&&d*(j+1)<=M;j++){
  const k=d*(j+1);N.set(k,(N.get(k)??0n)+w*weights[j]);
 }
 V=new Map([...N].filter(([,w])=>w>=den).map(([k,w])=>[k,w/den]));
 m1=cd(m1*(c*s+1000n),c*s);
 m3=cd(m3*(c*s**3n+1000n*(7n*p*p-2n*p+1n)),c*s**3n);
}
const tail=cd(32n*m3,27n*b*b*81n*6n);
return {W, T,tail,all:T+tail,Href,m3};}




const F=(a,b=1)=>[BigInt(a),BigInt(b)];
const A=([a,b],[c,d])=>[a*d+b*c,b*d], S=([a,b],[c,d])=>[a*d-b*c,b*d];
const M=([a,b],[c,d])=>[a*c,b*d], D=([a,b],[c,d])=>[a*d,b*c];
const lt=([a,b],[c,d])=>a*d<b*c, max=(a,b)=>lt(a,b)?b:a;
const sum=x=>x.reduce(A,F(0)), W0=10n**24n, mixc=S(F(1,24),F(1,35));
const seedU={11:450,13:482,17:510};
function m0(x,y,a,b,d){
 return [[BigInt(x),2,1],[BigInt(y),0,1],[BigInt(x*(a+d-1)),2,0],[BigInt(y*b),4,0],[BigInt(y*(d-1)),0,0]];
}
function smooth(H,D0,Z,deep){return S(S(S(H,D(D0,F(deep?500:100))),D(Z,F(deep?294:42))),mixc);}
function lower(H,D0,Z,X,G,p,deep){
 const L=smooth(H,D0,Z,deep), P=F(p-2,p);
 const C=sum([G,D(D0,F(20)),D(Z,F(7)),D(Z,F(42)),D(X,F(7)),F(1,120),D(X,F(42))]);
 return S(M(L,S(P,F(1,p*(p-1)))),D(C,F(p-1)));
}

return {replay,table,F,S,lt,smooth,m0};
})();
const Clip=(()=>{

function maxflow(G){
 let ans=0n,t=1;
 for(;;){
  const lv=new Int32Array(G.length).fill(-1),Q=[0];lv[0]=0;
  for(let i=0;i<Q.length;i++)for(const [j,,c] of G[Q[i]])if(c>0n&&lv[j]<0){lv[j]=lv[Q[i]]+1;Q.push(j);}
  if(lv[1]<0)return ans;
  const off=new Int32Array(G.length);
  const dfs=(i,u)=>{
   if(i===1)return u;
   for(;off[i]<G[i].length;off[i]++){
    const e=G[i][off[i]],[j,r,c]=e;if(!c||lv[j]!==lv[i]+1)continue;
    const a=dfs(j,u<c?u:c);if(a){e[2]-=a;G[j][r][2]+=a;return a;}
   }
   return 0n;
  };
  for(;;){const f=dfs(0,1n<<180n);if(!f)break;ans+=f;}
 }
}
const table={"11":290,"13":330,"17":250,"19":225,"23":275,"29":285,"31":270,"37":250,"43":285,"47":265,"53":305,"59":275,"61":270,"67":245,"71":285,"73":330,"79":310,"83":295,"89":275,"97":330,"101":320,"127":255,"149":325,"257":280,"499":260,"997":260};
function replay(table,lo,hi,A,B,e,capP,tracked){
const Y=100000,M=8192,E=16,W=10n**24n;
const composite=new Uint8Array(Y+1),primes=[];
for(let p=2;p<=Y;p++)if(!composite[p]){
 primes.push(p);if(p*p<=Y)for(let n=p*p;n<=Y;n+=p)composite[n]=1;
}
const b=BigInt(primes.length-1);
if(primes.length!==9592||11n**9n>=b*4n**9n)throw Error("prime count or tail log");
const cd=(n,d)=>(n+d-1n)/d;
const frac=(n,d=1n)=>[n,d],add=([n,d],[v,e])=>[n*e+v*d,d*e],
 mul=([n,d],[v,e])=>[n*v,d*e],sub=([n,d],[v,e])=>[n*e-v*d,d*e],
 sc=([n,d],z)=>[n*z,d];
const acc=(p,mode)=>[125n,mode===2?A:B]; // 1 / surviving axis mass
const shifted=(p,z,m)=>{
 const S=p-1n, a=z*S+1n;
 if(m===1)return [a,S];
 return [z**3n*S**3n+3n*z*z*S*S+3n*z*(p+1n)*S+(p*p+4n*p+1n),S**3n];
};
const moment=(mode,p,m)=>{
 if(mode===0)return frac(1n);
 const v=frac(2n**BigInt(m));
 if(mode===3)return v;
 if(mode===1)return shifted(p,2n,m);
 const [d,e]=acc(p,mode),t=frac(d,e*p*p);
 return add(v,mul(t,sub(shifted(p,3n,m),v)));
};
const prob=(mode,p,e)=>{
 if(mode===0)return frac(e===0?1n:0n);
 if(mode===3)return frac(e===1?1n:0n);
 if(e===0)return frac(0n);
 if(mode===1)return frac(p-1n,p**BigInt(e));
 const [a,b]=acc(p,mode);
 if(e===1)return frac(b*p*p-a,b*p*p);
 return frac(a*(p-1n),b*p**BigInt(e+1));
};

const S=2**tracked.length, other=e?6n:7n;
let V=[[[7n*(A-B),3,1],[other*(A-B),3,0]],[[BigInt(e?14:13)*B,4,0]]].map(m=>{
 const Q=new Map();for(const [z,a,b] of m)for(let i=0;i<=E;i++)for(let j=0;j<=E;j++){
  const [n,d]=mul(prob(a,5n,i),prob(b,7n,j)),w=z*n*W/d;if(!w)continue;
  const key=S*(i+1)*(j+1);Q.set(key,(Q.get(key)??0n)+w);
 }return Q;
});
const pop=x=>x?1+pop(x&(x-1)):0;
let total=0n;const by=[];
for(const pp of primes.filter(p=>p>=11&&p<=capP)){
 const p=BigInt(pp),s=p-1n,h=BigInt(table[pp]??(pp<1000?lo:hi)),c=1000n-h;
 const nc=2**tracked.filter(r=>r<pp).length;
 const G=Array.from({length:2+2*nc},()=>[]);
 const edge=(i,j,cap)=>{const ri=G[i].length,rj=G[j].length;G[i].push([j,rj,cap]);G[j].push([i,ri,0n]);};
 for(let side=0;side<2;side++){
  const linear=Array(2*nc).fill(0n),comb=new Map();
  for(const [key,w] of V[side]){
   if(w<10n**13n)continue; // omit tiny state weights from this lower bound only
   const mask=key%S,z=BigInt(Math.floor(key/S)),v=1000n*z-h*s;
   if(v<=0n)continue;
   const t=v*p*p,full=BigInt(2**pop(mask))*1000n*s*(p+1n);
   if(t>=full){
    for(let u=mask;;u=(u-1)&mask){linear[2*u]+=w*1000n*s*p;linear[2*u+1]+=w*1000n*s;if(!u)break;}
   }else{
    const ky=String(mask)+","+String(t);comb.set(ky,(comb.get(ky)??0n)+w);
   }
  }
  for(let j=0;j<linear.length;j++)if(linear[j]){if(side===0)edge(2+j,1,linear[j]);else edge(0,2+j,linear[j]);}
  for(const [key,w] of comb){
   const [bs,ts]=key.split(","),mask=Number(bs),t=BigInt(ts),id=G.length;G.push([]);
   if(side===0)edge(id,1,w*t);else edge(0,id,w*t);
   for(let u=mask;;u=(u-1)&mask){
    if(side===0){edge(2+2*u,id,w*1000n*s*p);edge(3+2*u,id,w*1000n*s);}
    else{edge(id,2+2*u,w*1000n*s*p);edge(id,3+2*u,w*1000n*s);}
    if(!u)break;
   }
  }
 }
 const raw=maxflow(G),saving=raw/(6125n*c*s*p*p);total+=saving;
 by.push([pp,String(saving),G.length]);
 if(pp===capP)break;
 const den=c*p**BigInt(E+1),wgt=[(c*p-1000n)*p**BigInt(E)];
 for(let j=1;j<=E;j++)wgt.push(1000n*s*p**BigInt(E-j));
 const idx=tracked.indexOf(pp);
 V=V.map(K=>{
  const N=new Map();for(const [k,w] of K)for(let j=0;j<=8&&Math.floor(k/S)*(j+1)<=M;j++){
   const q=S*Math.floor(k/S)*(j+1)+((k%S)|(j>0&&idx>=0?1<<idx:0));N.set(q,(N.get(q)??0n)+w*wgt[j]);
  }
  return new Map([...N].filter(([,w])=>w>=den*10n**11n).map(([k,w])=>[k,w/den]));
 });
}
return {total,by};}

return {replay,table};
})();

const {F,S,lt,smooth,m0}=Grid, W=10n**24n;
const tailEnd=1000000,comp=new Uint8Array(tailEnd+1),late=[];
let count=0;
for(let p=2;p<=tailEnd;p++)if(!comp[p]){
 count++;if(p>100000)late.push(p);
 if(p*p<=tailEnd)for(let q=p*p;q<=tailEnd;q+=p)comp[q]=1;
}
const b=BigInt(count-1);
if(count!==78498||11n**11n>=b*4n**11n)throw Error("prime tail");
const ceil=(n,d)=>(n+d-1n)/d;
function extend(m){
 let T=0n;
 for(const pp of late){
  const p=BigInt(pp),s=p-1n;
  T+=ceil(4000000000n*m,27n*550n*450n**2n*s**3n);
  m=ceil(m*(550n*s**3n+1000n*(7n*p*p-2n*p+1n)),550n*s**3n);
 }
 return T+ceil(320n*m,27n*b*b*121n*109n);
}
let survivors=0, cases=0;
for(const A of [4,5])for(const d of [2,3])for(let a=0;a<=6-2*d;a++){
 const B=7-A,b=6-2*d-a,L=smooth(F(A*(a+d)+B*(b+d),175),F(Math.max(a+d,b+d),7),F(7,25),false);
 const q=Grid.replay(Grid.table,300,280,BigInt(A),BigInt(B),25n,m0(A,B,a,b,d),[]);
 const U=F(q.Href*q.all,175n*W);cases++;
 if(!lt(U,L)){
  if(A!==5||B!==2||a!==0||b!==2||d!==2)throw Error(["coarse branch",A,B,a,b,d]);
  survivors++;
 }
}
if(cases!==8||survivors!==1)throw Error("enumeration");
for(const [e,pmax,hi] of [[0,37,280],[1,127,330]]){
 const A=24n,B=10n,w=BigInt(7-e),v=BigInt(13+e);
 const mix=[[7n*A,2,1],[7n*B,0,1],[w*A,2,0],[v*B,4,0],[w*B,0,0]];
 const q=Grid.replay(Grid.table,300,hi,A,B,125n,mix);
 const L=smooth(F(q.Href,6125n),F(27,49),F(34,125),true);
 const U=F(q.Href*(e?q.T+extend(q.m3):q.all),6125n*W);
 const sv=Clip.replay(Clip.table,300,hi,A,B,Boolean(e),pmax,[11,13,17,19,23,29,31,37]).total;
 const U1=S(U,F(sv,W));
 if(!lt(U1,L))throw Error(["wide 125",e,String(sv)]);
 const [gn,gd]=S(L,U1);
 console.log(e, String(sv),Number(gn)/Number(gd));
}

~~~
