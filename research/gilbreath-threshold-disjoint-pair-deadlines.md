# Individually inconclusive Gilbreath cuts improve the exact noisy deadline

This extends [Euler's individually successful menu](https://github.com/eliottcassidy2000/math/blob/b6c3b99a8e1a637b7c7e7bdd2f9556def1325852/research/euler-gilbreath-threshold-cut-erasure-price.md) in the [same 8,192-gap, cap-36, five-row model](https://github.com/eliottcassidy2000/math/blob/02d759fe9766bcb84522f5976cf9bc37071f72a1/research/gilbreath-five-row-upper-threshold-all-8192-cuts.md). Permit **all** physical threshold addresses, each read once. The good report at cut j is that its endpoint is at most the actual endpoint. Write d(D) for the largest guaranteed distance between the actual report and any bad full tape using a bank of cuts no later than D. Then

    d(D) = max(0,D−44),    1 ≤ D ≤ 1152.

This is an exact deadline for up to t wrong bits and e flagged erasures when 2t+e ≤ 1107: the earliest cut is 45+2t+e. In particular d(204)=160 rather than 159; d(1152)=1108 rather than 1069. This is a finite observation theorem with the baseline colors exact, not an estimate on prime gaps or an infinite wall proof.

## Why the bank wins

By cut 91 every true gap is still its least positive residue representative, so passing cut j≤44 forces the true gap prefix through j. That is the bridge from one cumulative threshold to an initial state in the deep computation.

Run the exact deep, bad-only filter to cut 91 with the first six gaps fixed. Keep the minimum cumulative half-gap sum on each six-slot state thereafter. For every cut in B={204}∪[1115,1152] except 1150, the smallest bad endpoint is exactly 16 above the true endpoint even if no suffix beyond the cut is required. At 1150 that gap becomes 0; fixing the first 44 gaps instead raises it to 64. The replay below proves these inequalities for all prefixes having a bad flag by cut 91. Every bad full tape has that flag, by the five-row reset used in the original census.

For each exceptional cut up to D, pair it with a distinct early cut in [6,44]. Reserve 44 for 1150 if needed: the other 38 early cuts are enough for the other 38 exceptions. For every such pair, no bad tape can agree with the true tape at both coordinates. Pair coordinates are disjoint from the individually successful cuts [45,1114] minus {204}. Thus each pair adds one guaranteed disagreement. At cut 204 alone pair 44 with 204. This construction yields d(D)≥max(0,D−44). It uses no repeated physical measurement.

## Sharpness and the price for the deadline

The existing cut-44 witness is a bad *full* tape agreeing at every address ≤44. For any bank that tape can disagree at most max(0,D−44) times. Thresholds higher than the actual endpoint only weaken discrimination. The standard disjoint-error-balls argument gives the error and erasure guarantee precisely at distance 2t+e+1.

For desired distance d≤159, d distinct cuts realize the earliest deadline. At d=160, the earliest deadline 204 costs **161** distinct reads: add the pair {44,204} to all 159 individually successful earlier cuts. More generally if a bank of exactly d cuts attains distance d, every cut in it must be individually successful, because any one failed cut has some full bad tape agreeing there. In particular every gain over the individually successful count costs at least one extra coordinate; this proves the price 161 at cut 204 but does not assert optimal bank size for the large-fault cases.

## Cross-session lenses

- [Quartic tournament edit bands](https://github.com/eliottcassidy2000/math/commit/1020290c773140d35b856b52127bd799516b55da): an interaction term can survive while its two marginal screens fail. Here the exact interaction is emptiness of the joint agreeing fiber.
- [Dyadic marked clocks](https://github.com/eliottcassidy2000/math/commit/eed957ff3c94dde33acc5c89646b84591598d1fc): the same exact period does not force the same odd-shift Smith comparison. Likewise identical individual threshold status does not force identical paired status. The cut 1150 switch is a concrete distinction.
- [Cauchy's four consecutive Pollock totals](https://github.com/eliottcassidy2000/math/commit/d04e2df7303383763f10870c42d265967b770203): a named singleton frees a fourth representation while maintaining cross-witness distinctness. Here reserving one named early address (44) repairs one exceptional pair without reusing evidence. This is a bookkeeping analogy, not a transfer of the cubic identity.

## Replay

Run this JavaScript under Node. It only transports to 1152; it does not recompute the entire earlier census or its cut-44 witness.

~~~js

function primePanel() {
 const marked=[], composite=new Uint8Array(90000);
 for(let p=2;marked.length<8194;p++) if(!composite[p]) {
   marked.push(p); for(let q=p*p;q<composite.length;q+=p) composite[q]=1;
 }
 if(marked.at(-1)!==84053) throw Error("wrong panel");
 return marked.slice(2).map((p,i)=>(p-marked[i+1])/2);
}
const N=8192, D=100, actual=primePanel();
const step=(old,u)=>{
 const d=[u]; for(let j=0;j<Math.min(old.length,D);j++) d.push(Math.abs(d[j]-old[j]));
 return d;
};


const H=5,cut=91,lim=Array.from({length:H+1},(_,i)=>64**i),colors=[[]],pref=[0];
for(let i=1;i<=N;i++){colors.push(step(colors[i-1],actual[i-1]).slice(0,H+1));pref.push(pref.at(-1)+actual[i-1]);}
const trueD=[[]];for(let i=1;i<=cut;i++)trueD.push(step(trueD[i-1],actual[i-1]));
const ch=a=>String.fromCharCode(...a), pack=a=>a.slice(0,H+1).reduce((s,x,j)=>s+x*lim[j],0);
function arcs(a,n,out){
 const c=colors[n];
 src:for(let u=(c[0]&7)||8;u<=36;u+=8){
  let k=u,v=u;
  for(let j=1;j<=H;j++){
   v=Math.abs(v-Math.floor(a/lim[j-1])%64);
   if((v^c[j])&7)continue src;
   k+=v*lim[j];
  }
  out(k,u);
 }
}
function early(j,back=null){
 let P=new Map([[ch(trueD[j])+(trueD.slice(1,j+1).some(d=>d.at(-1)>1)?"!":""),pref[j]]]),peak=1;
 for(let n=j+1;n<=cut;n++){
  const Q=new Map(),a=colors[n];
  for(const [k,c] of P)src:for(let u=(a[0]&7)||8;u<=36;u+=8){
   const f=[u];for(let h=1;h<n;h++){
    const v=Math.abs(f[h-1]-k.charCodeAt(h-1));f.push(v);
    if(h<=H&&h<n-1&&((v^a[h])&7))continue src;
   }
   const b=k.length>n-1||f.at(-1)>1;
   if(n===cut&&!b)continue;
   const r=n===cut?pack(f):ch(f)+(b?"!":"");
   if(n===cut&&back&&!back.has(r))continue;
   const cost=c+u;if(!Q.has(r)||Q.get(r)>cost)Q.set(r,cost);
  }
  P=Q;peak=Math.max(peak,Q.size);
 }
 return {P,peak};
}





const tests=[204,...Array.from({length:38},(_,i)=>1115+i)];
function conditioned(j) {
 let P=early(j).P, out=[];
 for(let n=cut+1;n<=1152;n++){
  const R=new Map();for(const [a,c] of P)arcs(a,n,(b,u)=>{
   const v=c+u;if(!R.has(b)||R.get(b)>v)R.set(b,v);
  }); P=R;
  if(tests.includes(n))out.push(2*(Math.min(...P.values())-pref[n]));
 }
 return out;
}
const small=conditioned(6), large=conditioned(44), q=tests.indexOf(1150);
if(!small.every((x,i)=>x===(i===q?0:16))||large[q]!==64)throw Error("incorrect joint threshold certificate");
console.log(JSON.stringify({tests,firstSix:small,first44At1150:large[q]}));
~~~
