# Retiming contiguous handoff guards, and the exact eleven-wheel waiver budget

This extends [Euler's forward-sided four-checkpoint obstruction](https://github.com/eliottcassidy2000/math/blob/1b5200622745ec8fc3aabd506c84f156c2ed83b6/research/gilbreath-quartic-eleven-wheel-four-guard-two-lap-obstruction.md) and separates it from the [full-wheel multi-request repair budget](https://github.com/eliottcassidy2000/each-problem/blob/bab33a9cf78f3542f79692f58c23440080e63363/gilbreath/quartic-local-dead-triple-census-and-flexible-guard.md). Here each toggle still changes exactly one request. A waiver permits a single toggle without the handoff guard, but its incoming state must still be safe at the current checkpoint.

## A placement invariance that does not depend on arithmetic

Let safe states be any time-indexed subsets of any fixed move graph. Under a contiguous w-checkpoint guard, a switch into time p must have both states safe from p−h through p+w−1−h, with 0≤h<w. **Any two placements of the guard give a bijection of bi-infinite schedules**, preserving periods, the sequence of named states, and toggle costs.

Given a schedule for h and a placement h', delay all switch times by δ=h'−h (negative means advance). The guard windows of individual switches are literally unchanged. It only remains to check a state between switches. For δ>0, the new state at t was the old state at t−δ. If the old schedule has no switch in (t−δ,t], that palette was already safe at t. Otherwise the first switch p in that interval checked the old outgoing state through p+w−1−h≥t, because δ≤w−1−h. For δ<0, use the last switch between t and t−δ: it checked the incoming state back through time t because −δ≤h. Thus the retimed state is safe everywhere. The inverse retiming gives bijectivity. This proof applies with any number of simultaneous changed coordinates if the move graph permits them; it does not apply unchanged to guard waivers or to a specified finite endpoint phase.

## Sharp eleven-wheel results

For guard width three there are exactly **168** intercepts with a closed eleven-clock, for every placement. At width four no schedule survives, regardless of placement. Stronger, at every width-four placement the union of all reachable states already dies before the next return when started at a phase with fewest safe palettes. Pointwise safety is satisfied at **756** intercepts. The counts of minimum waivers per eleven-lap for guard (p−1,p,p+1,p+2) are:

| Minimum waivers | Intercepts |
|---|---:|
| 1 | 672 |
| 2 | 28 |
| 3 | 28 |
| No closed physical schedule even with all toggles waived | 28 |
| Some phase has no safe palette | 14259 |

So one waived overlap pays for most favorable eleven-wheel intercepts; **three** are genuinely necessary for some of them. This is not a repair law for arbitrary periods or true prime runs. The phase chosen for the finite death test matters: starting at phase zero instead can preserve a transient one-lap return with different endpoints even when the least-safe phase cannot survive eleven steps. That does not conflict with the placement bijection for complete schedules.

For the replay, store reachable sets as 81-bit masks. A zero-cost transition uses the guarded intersection at the current phase, with holds tested only at the current checkpoint. A one-cost transition may toggle whenever the target is safe at the current checkpoint. Transfer the sets with cost-indexed Boolean layers for each legal start, and test the diagonal after eleven steps. Shifting to a least-safe phase is exact for closed schedules, and yields a short no-return witness for width four.

Archive controls: [carry-invariant Frey signs](https://github.com/eliottcassidy2000/math/commit/cf3b8914ce3d92c7d11f9a4afd8e477f8cef846f) show why actual join intervals, rather than counts of joins, should be transported; [Farey clock reflection](https://github.com/eliottcassidy2000/math/commit/e7443a6584a4d7f04445974f903c8f24b3899154) separates a parameter symmetry from its reported clock times; [wild inertia finite precision](https://github.com/eliottcassidy2000/math/commit/0279a9c6e529644a25caf2c8ebe9c2453c414ec2) supplies an unrelated example of a coarse restriction hiding the comparison mark.

```js
const check=()=>{
const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const res=[];
const F=(1n<<81n)-1n, Mv=adj.map(l=>l.reduce((s,j)=>s|1n<<BigInt(j),0n));
const tab=Array.from({length:11},(_,i)=>Array.from({length:256},(_,b)=>{let x=0n;for(let j=0;j<8&&i*8+j<81;j++)if(b>>j&1)x|=Mv[i*8+j];return x;}));
const spread=q=>{let t=0n;for(let i=0;q;q>>=8n,i++)t|=tab[i][Number(q&255n)];return t};
const bc=x=>x.toString(2).replace(/0/g,"").length;
for(const [d,lengths] of [[11,[3,4]]]){
 const R=new Uint32Array(Q);for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
 const B=[];for(let b=0;b<Q;b++){
 const S=Array(d).fill(F);for(let i=0;i<banks.length;i++){const q=banks[i].reduce((m,s)=>m|R[norm(s-b)],0);for(let p=0;p<d;p++)if(q>>p&1)S[p]&=~(1n<<BigInt(i));}
 if(S.every(Boolean))B.push([b,S]);}
 const out=[];
 for(const w of lengths)for(let h=0;h<w;h++){
 let survives=0,two=0,max=0,min=0,W=[], waivers={},exceptions=[], localWitness=null;
 for(const [b,A] of B){
 const G=A.map((_,p)=>{let q=F;for(let j=-h;j<w-h;j++)q&=A[(p+d+j)%d];return q;});
 const adv=(s,p)=>(s&A[p])|(spread(s&G[p])&G[p]);
 let r0=A.map(bc).indexOf(Math.min(...A.map(bc))),x=A[r0],lim=0,tr=[bc(x)];
 for(let j=1;j<=2*d&&x;j++){x=adv(x,(r0+j)%d);tr.push(bc(x));if(x)lim=j;}
 max=Math.max(max,lim);
 if(lim>=d)min++;
 if(lim>=2*d)two++;
 if(lim>=d)for(let q=A[r0];q;q&=q-1n){let z=q&-q,v=z;for(let j=1;j<=d&&v;j++)v=adv(v,(j+r0)%d);if(v&z){survives++;W.push(b);break;}}
 if(w===4&&h===1){
 let best=d+1;
 for(let q=A[r0];q;q&=q-1n){
  const u=q&-q;let S=Array(d+1).fill(0n);S[0]=u;
  for(let j=1;j<=d;j++){
   const p=(j+r0)%d, T=Array(d+1).fill(0n);
   for(let t=0;t<=j&&t<best;t++){
    T[t]=adv(S[t],p);
    if(t&&S[t-1])T[t]|=spread(S[t-1])&A[p];
   }S=T;
  }
  for(let t=0;t<best;t++)if(S[t]&u){best=t;break;}
 }
 const key=best>d?"none":best;waivers[key]=(waivers[key]??0)+1;
 if(best===2&&exceptions.length<4)exceptions.push([b,r0,tr]);
 if(best===1&&!localWitness)localWitness=[b,r0,tr];
 }
 }
 out.push({w,h,one:min,two,survives,max,first:W[0]??null,waivers,exceptions,localWitness});
 }
 res.push({d,pointwise:B.length,out});
}return res;};return replay();};
const out=check();
if(JSON.stringify(out)!=="[{\"d\":11,\"pointwise\":756,\"out\":[{\"w\":3,\"h\":0,\"one\":168,\"two\":168,\"survives\":168,\"max\":22,\"first\":86,\"waivers\":{},\"exceptions\":[],\"localWitness\":null},{\"w\":3,\"h\":1,\"one\":168,\"two\":168,\"survives\":168,\"max\":22,\"first\":86,\"waivers\":{},\"exceptions\":[],\"localWitness\":null},{\"w\":3,\"h\":2,\"one\":168,\"two\":168,\"survives\":168,\"max\":22,\"first\":86,\"waivers\":{},\"exceptions\":[],\"localWitness\":null},{\"w\":4,\"h\":0,\"one\":0,\"two\":0,\"survives\":0,\"max\":10,\"first\":null,\"waivers\":{},\"exceptions\":[],\"localWitness\":null},{\"w\":4,\"h\":1,\"one\":0,\"two\":0,\"survives\":0,\"max\":10,\"first\":null,\"waivers\":{\"1\":672,\"2\":28,\"3\":28,\"none\":28},\"exceptions\":[[1031,8,[27,27,0]],[1033,8,[27,27,0]],[1037,8,[27,27,0]],[1039,8,[27,27,0]]],\"localWitness\":[86,6,[27,27,54,81,81,54,54,54,54,54,54,0]]},{\"w\":4,\"h\":2,\"one\":0,\"two\":0,\"survives\":0,\"max\":10,\"first\":null,\"waivers\":{},\"exceptions\":[],\"localWitness\":null},{\"w\":4,\"h\":3,\"one\":0,\"two\":0,\"survives\":0,\"max\":10,\"first\":null,\"waivers\":{},\"exceptions\":[],\"localWitness\":null}]}]")throw Error("eleven-wheel transport and waiver census");
```

## Two more projections: modulus 13 and the first nine-checkpoint obstruction at 21

The same transfer can distinguish a failed two-palette menu from all 81 palettes:

* At modulus 13, all 15015 intercepts are pointwise safe (some palette is safe at each individual phase). Nevertheless at width one none even completes one lap from phase zero with physical one-bit moves; the longest frontier from phase zero has eleven transitions. Stronger guards cannot help. Thus every hypothetical period with gcd 13 fails for every intercept, not only the universal test at intercept three.
* At modulus 21, [Nemenyi’s two-palette frontier](https://github.com/eliottcassidy2000/math/blob/beb4470f02b9c80d7714391fd890e02146e55000/research/gilbreath-quartic-two-palette-sharp-handoff-gap-law.md) is sharp even with **all** 81 states: at width eight exactly 72 intercepts have a closed 21-lap; at width nine, 76 intercepts complete one transient lap, but none completes two aligned laps. The result is independent of placement for complete schedules by retiming; the transient counts were checked separately for every placement. At width nine, no repeat with gcd(L,15015)=21 can work. These computations leave larger gcds and actual prime tapes untouched.

The verified bitset replay for this addendum computes all placements explicitly:
```js

const replay=()=>{
const D=[0,2,6,8,30,32,36,38],N=[60,62,66,68,-30,-28,-24,-22],P=[3,5,7,11,13],Q=15015;
const norm=x=>((x%Q)+Q)%Q;
const shifts=[];
for(let s=0;s<Q;s++){
 if(!D.every(d=>P.some(p=>(s+d)%p===0)))continue;
 const A=D.reduce((m,d,i)=>m|(P.slice(0,4).some(p=>(s+d)%p===0)?1<<i:0),0);
 const B=N.reduce((m,d,i)=>m|(P.some(p=>(s+d)%p===0)?1<<i:0),0);
 shifts.push([s,A,B]);
}
const f=Array.from({length:Q},(_,j)=>norm(norm(j*j)**2+3*j));
const E=Array.from({length:256},(_,e)=>e).filter(e=>!(e&(e>>4)&15));
const banks=E.map(e=>shifts.filter(([s,a,b])=>(a&(255^e))===(255^e)&&(b&e)===e).map(x=>x[0]));
const adj=E.map((e,i)=>E.map((x,j)=>[x^e,j]).filter(([x])=>x===0||(x&(x-1))===0).map(x=>x[1]));

const res=[];
const bc=x=>{let n=0n;for(;x;x&=x-1n)n++;return Number(n)};
const F=(1n<<81n)-1n, Mv=adj.map(l=>l.reduce((s,j)=>s|1n<<BigInt(j),0n));
const spread=q=>{let t=0n;for(let i=0;q;q>>=1n,i++)if(q&1n)t|=Mv[i];return t};
for(const [d,lengths] of [[11,[3,4]],[13,[1,2,3,4]],[21,[8,9]]]){
 const R=new Uint32Array(Q);
 for(let j=0;j<Q;j++)R[f[j]]|=1<<(j%d);
 const B=[];
 for(let b=0;b<Q;b++){
 const S=Array(d).fill(F);
 for(let i=0;i<banks.length;i++){const q=banks[i].reduce((m,s)=>m|R[norm(s-b)],0);for(let p=0;p<d;p++)if(q>>p&1)S[p]&=~(1n<<BigInt(i));}
 if(S.every(Boolean))B.push([b,S]);
 }
 const out=[];
 for(const w of lengths)for(let h=0;h<w;h++){
 let survives=0,two=0,max=0,min=0,W=[], waivers={};
 for(const [b,A] of B){
 const G=A.map((_,p)=>{let q=F;for(let j=-h;j<w-h;j++)q&=A[(p+d+j)%d];return q;});
 const adv=(s,p)=>(s&A[p])|(spread(s&G[p])&G[p]);
 let x=A[0],lim=0;for(let j=1;j<=2*d&&x;j++){x=adv(x,j%d);if(x)lim=j;}
 max=Math.max(max,lim);
 if(lim>=d)min++;
 if(lim>=2*d)two++;
 if(lim>=d)for(let q=A[0];q;q&=q-1n){let z=q&-q,v=z;for(let j=1;j<=d&&v;j++)v=adv(v,j%d);if(v&z){survives++;W.push(b);break;}}
 if(d===11&&w===4&&h===1){
 let best=d+1;
 for(let q=A[0];q;q&=q-1n){
  const u=q&-q;let S=Array(d+1).fill(0n);S[0]=u;
  for(let j=1;j<=d;j++){
   const p=j%d, T=Array(d+1).fill(0n);
   for(let t=0;t<=j&&t<best;t++){
    T[t]=adv(S[t],p);
    if(t&&S[t-1])T[t]|=spread(S[t-1])&A[p];
   }S=T;
  }
  for(let t=0;t<best;t++)if(S[t]&u){best=t;break;}
 }
 const key=best>d?"none":best;waivers[key]=(waivers[key]??0)+1;
 }
 }
 out.push({w,h,one:min,two,survives,max,first:W[0]??null,waivers});
 }
 res.push({d,pointwise:B.length,out});
}
return res;};const out=replay(),t=out.find(x=>x.d===13),v=out.find(x=>x.d===21);if(t.pointwise!==15015||t.out.some(x=>x.one||x.max!==11)||v.pointwise!==980||v.out.some(x=>x.w===8?(x.survives!==72||x.two!==72):(x.one!==76||x.two!==0)))throw Error('additional projection census');
```
