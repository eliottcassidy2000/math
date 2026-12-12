# Rule 30 endpoint recovery in at most 2m−1 modular coordinate reads

The [physical marked rim clock](https://github.com/eliottcassidy2000/math/commit/544aed9b076002c43f8b8bd792bd37d7767c8ead) gives a half-sum H_i at each available doubling anchor i, with exact anti-period 2^(i−1) for i≥2. The earlier [complex chord inverse](littlewood_rule30_raw_clock_phase_and_chord_inverse_20261212.md) recovered both endpoints from a full scalar trace in characteristic zero. For the same physical clock, **the unordered endpoints modulo 2^m can be recovered over any odd modulus M≥3 with at most 2m−1 chosen coordinate reads**, starting at m≥3. No root of unity or Fourier coefficient has to be invertible modulo M.

A coordinate read chooses a common shift s and one anchor i, and returns the normalized marked slope H_i(a+s)+H_i(b+s) modulo M. Thus the shifts move the complete window without changing its remainder; the two endpoints retain their separation. A physical window has endpoints of the same parity, but the decoding argument works even on the enlarged oracle allowing both parities. It assumes that the rim tables, not the hidden shift, are known from the fixed seed. The read bound does not count preprocessing the tables.

## Two base anchors

The actual base tables are H₂=(0,2,0,−2) and H₃=(2,4,2,0,−2,−4,−2,0), as regenerated below. Reading anchor 2 at consecutive shifts s=0,1 gives the sum of two points among the four signed coordinate vectors with nonzero entries ±2. Because M is odd, the only ambiguity is the two antipodal pairs modulo 4.

If that ambiguity occurs, every lift modulo 8 is uniquely written {a,a+2} in some cyclic direction of the parameter a (an unordered gap of −2 is just the same ordered representation with the endpoints swapped). Their H₃ reads are shifts of
```
(H₃(t)+H₃(t+2))_t = (4,4,0,−4,−4,−4,0,4).
```
Its eight cyclic triples of consecutive entries are distinct, even modulo M because 4,−4,0 remain distinct. Three more queries resolve the base all the way to modulo 8. If the anchor-2 pair was already identified, use the generic lift below at i=3.

## Each subsequent bit pair takes at most two reads

Assume the unordered endpoints are known modulo L=2^(i−1). If their lower residues are distinct a₀,b₀, set A(s)=H_i(s+a₀) and B(s)=H_i(s+b₀) modulo M. By the half-period sign flip, the four possible lifted signals are ±A(s)±B(s), with independent signs.

Choose a shift with A(s)≠0. If B(s)=0, the read determines the sign of A; if B(s)≠0 and B(s)≠±A(s), all four replies differ. In the remaining case exactly one reply can leave two candidates. They are distinct full signals: different signs on only one summand cannot cancel a nonzero shift of H_i, and equality after reversing both signs would force A=±B identically. The latter is impossible. Over any odd modulus H_i has exact period 2L (its consecutive difference is ±2, and a half-period negates it); an equality of shifts with negative sign could only occur at shift L, since twice that shift would be a period. The two lower residues are distinct modulo L. Thus if two candidates remain, a second separating shift resolves them, chosen by comparing the two known hypotheses.

When both lower residues equal a₀, the three lifts have signals 2A, 0, and −2A, distinguished in one read wherever A≠0. The base costs at most five by modulo 8, followed by at most two per higher level. For fixed M the information lower bound is Ω(m), even on same-parity endpoints: there are (2^m/2)(2^m/2+1) unordered physical pairs including equal endpoints, and M possible residues per coordinate read.

This also closes the **full scalar trace** inverse over odd moduli whenever every layer weight is a unit. For a trace g(s)=Σ_i w_i[H_i(a+s)+H_i(b+s)], average g over shifts by multiples of 2^i. The average keeps layers at most i and kills every higher layer by its half-period sign. Differences of successive averages and division by w_i recover each marked layer from the full scalar trace, to which the argument above applies. These averages are exact because their denominators are powers of two; they are not counted as single raw queries.

## Exact replay
```js
const N=256,W=17,row=new Uint8Array(W);row[0]=1; const cols=Array.from({length:W},()=>new Uint8Array(N));
for(let t=0;t<N;t++){
 for(let j=0;j<W;j++)cols[j][t]=row[j];
 for(let j=W-1;j>0;j--)row[j]^=row[j-1]|(row[j-2]??0);
}
const H=[null,null];let old=1;
for(let j=1;j<W;j++){
 let p=1;while(cols[j].some((a,t)=>a!==cols[j][(t+p)%N]))p*=2;
 if(p<=old)continue;old=p;if(p===2)continue;
 const z=Array.from(cols[j].slice(0,p),(b,t)=>(2*b-1)*(t%2?-1:1)),a=[z.slice(0,p/2).reduce((x,y)=>x+y)];
 for(let t=1;t<p;t++)a[t]=a[t-1]-2*z[t-1];H.push(a);
}
const mod=(x,n)=>((x%n)+n)%n;
function pairs(n){const A=[];for(let a=0;a<n;a++)for(let b=a;b<n;b++)A.push([a,b]);return A;}
function solve(m,M,hidden){
 let q=0;
 const val=(i,s,[a,b])=>mod(H[i][(a+s)%H[i].length]+H[i][(b+s)%H[i].length],M);
 const read=(i,s)=>{q++;return val(i,s,hidden);};
 let cand=pairs(4);
 for(const s of [0,1]){const v=read(2,s);cand=cand.filter(z=>val(2,s,z)===v);}
 let lower,i0=3;
 if(cand.length===2){
  let base=Array.from({length:8},(_,a)=>[a,(a+2)%8].sort((x,y)=>x-y));
  for(const s of [0,1,2]){const v=read(3,s);base=base.filter(z=>val(3,s,z)===v);}
  if(base.length!==1)throw Error("base");lower=base[0];i0=4;
 }else{if(cand.length!==1)throw Error("first");lower=cand[0];}
 for(let i=i0;i<=m;i++){
  const [a,b]=lower,P=1<<i,L=P/2;
  let lifts=a===b?[[a,a],[a,a+L],[a+L,a+L]]:[[a,b],[a,b+L],[b,a+L],[a+L,b+L]];
  const s=H[i].findIndex((_,s)=>mod(H[i][(a+s)%P],M)!==0),v=read(i,s);
  lifts=lifts.filter(x=>val(i,s,x)===v);
  if(lifts.length>2)throw Error("too many");
  if(lifts.length===2){
   const t=H[i].findIndex((_,t)=>val(i,t,lifts[0])!==val(i,t,lifts[1]));
   if(t<0)throw Error("alias");const w=read(i,t);lifts=lifts.filter(x=>val(i,t,x)===w);
  }
  if(lifts.length!==1)throw Error("lift");lower=lifts[0];
 }
 if(String(lower)!==String(hidden)||q>2*m-1)throw Error("decoder");
 return q;
}
let count=0,worst={};
for(let m=3;m<=8;m++)for(const M of [3,5,9,15,101])for(const ab of pairs(1<<m)){
 worst[m]=Math.max(worst[m]??0,solve(m,M,ab));count++;
}
console.log({count,worst});
```
The replay tests all unordered pairs through 256 phases, including the parity-unrestricted hypothetical oracle, over five odd moduli (two composite). It checks 219,660 endpoint cases and observes the stated query upper bound in every width. It does not claim the precise constant 2 is optimal for every modulus.
