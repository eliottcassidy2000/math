# Periodic Gilbreath control: exact five-prime threshold 1181; six-prime fence through 1365

22 December 2026. This starts from [Riemann's four-prime branch classification and fifth-prime refinement](https://app.slack.com/archives/C0CR5PHT4LR/p1797944049700169), in the same independent-start modular model as [Erdős's center-state construction](https://github.com/eliottcassidy2000/math/blob/de1b4f2e4da5b1b6bb994167dd972f096dfc8ba4/research/erdos-gilbreath-periodic-control-3-5-7-wheel-gate-105-exclusion.md). It is an obstruction to periodic selective-prime rails, not a statement about actual prime adjacency or a proof of Gilbreath.

Let e be nonconstant and periodic with d letters in {-1,0,1} and signed sum S<0, where -dS is nonsquare. Safety at q means an initial position and velocity can be chosen so that some residue is absent from the infinite modular orbit. **The least d safe at 3,5,7,11,13 is 1181**. No such rail is safe also at 17 for d≤1365.

## Fifth-prime threshold

The other Riemann branches need |S|≥1365 (11-active) or ≥3003 (5-active) after prime 13. Thus in the range d≤1365 the only possible charge is S=-1155 from the four-zero-mean branch. Prime 13 must be active: 13 does not divide S, and 13 dividing d would make an affine phase cover the field.

If its mean a=S/d is not -1 mod 13, a run of -1 controls has at most 10 steps: 11 such steps plus their two starting centers give 13 samples from a quadratic with nonzero leading coefficient. Its image has 7 values, but only 6 centers are permitted. Thus if B=d-1155 is the total lifted cost of letters e+1, d≤11B (there are at most B nonnegative-control letters). This is impossible through 1181. For a=-1, B is a multiple of 13, and only B=13 or 26 need inspection.

The allowed center set for a=-1 at 13 is {1,3,4,9,10,12}. A long zero-cost run forces slope zero, since otherwise the centers follow an affine progression inside this six-point set, for at most five transitions. With total cost 13 or 26 there are at most B positive-cost letters, hence some long zero-cost run. Start at a diagonal state on it. The cumulative cost since that start equals the slope mod 13; each return to slope zero splits the walk into excursions of cost a positive multiple of 13, with arbitrary waits at diagonal states. Between returns all zero-cost chains are finite. For B=13 there are exactly six closed excursions (before attaching the forced waiting time); replay at q=3 rejects all. For B=26 one can use a single excursion skipping intermediate charge 13, or a pair of cost-13 excursions. Exact rotation representatives at five primes: 82, all of shape
```
+++++0+ (-)^g +0+++++ (-)^(1167-g)
```
with the two named excursions from center 10 to 12 and back. The smallest g is 5. For that g, starts with x=0 and velocities (1,4,0,2,0) mod (3,5,7,11,13) omit respectively {1},{2},{2},{4,5},{8}. It has S=-1155, weighted first-block displacement contribution J=-667499, and -dS=1364055, between 1167² and 1168².

## Sixth-prime fence

For each active mean at 13 or 17, compute the minimum mean of any directed cycle in its center graph. A shortest simple cycle has length at most the number of vertices, so for every start it is enough to record the minimum cost exact-length walk returning there for lengths up to that number. Initializing at mean zero is safe for our purpose: if all cycles are positive or absent, every negative candidate is rejected anyway. All arithmetic is integer. With d≤1365 and S=-1155, the two separate one-prime tests leave only d=1246,1298,1314,1337,1354. On the simultaneous 13×17 center graph the SCC sizes and clipped minima in that order are (8,0),(15,0),(43,-5/43),(23,0),(15,-11/15). None admits the required negative mean S/d. This avoids the full six-way graph.

Archive translations: [continued-fraction return monoid](https://github.com/eliottcassidy2000/math/blob/0559c9706ae6852c6d9da8cc85e0f23044989573/01-canon/theorems/THM-853-closed-cf-return-semigroup.md) suggests composing named first returns rather than counting raw words; [Wick/dihedral return cancellation](https://github.com/eliottcassidy2000/math/blob/0559c9706ae6852c6d9da8cc85e0f23044989573/01-canon/theorems/THM-2070-horizontal-wick-embedding-and-dihedral-return-cancellation.md) distinguishes support return from a weighted charge; [Nim's chorded-circle carry layers](https://github.com/eliottcassidy2000/math/blob/0559c9706ae6852c6d9da8cc85e0f23044989573/05-knowledge/results/nim39_fraction_dynamics_20261210/GAUSS-CARRY-STAIRCASE.md) gives an unrelated example in which the first carry layer, not the apparent geometric region, controls the count.

## JavaScript replay

```js
const m=(x,p)=>(x%p+p)%p;
function g(qs,as){let A=qs.map((p,j)=>{let a=as[j];if(!a)return Array.from({length:p-1},(_,i)=>i+1);let R=new Set(Array.from({length:p},(_,x)=>m(a*((p+1)/2)*x*x,p)));return Array.from({length:p},(_,i)=>i).filter(x=>!R.has(m(-x,p)));});let V=[[]];for(const a of A)V=V.flatMap(z=>a.flatMap(u=>a.map(v=>[...z,u,v])));let I=new Map(V.map((v,i)=>[v.join(),i]));return {V,E:V.map(v=>[-1,0,1].map(e=>I.get(qs.flatMap((p,i)=>[v[2*i+1],m(2*v[2*i+1]-v[2*i]+e-as[i],p)]).join())??-1))};}
function scc(E){let idx=new Int32Array(E.length).fill(-1),low=new Int32Array(E.length),on=new Uint8Array(E.length),S=[],st=[],cur=0;function f(v){idx[v]=low[v]=cur++;on[v]=1;st.push(v);for(const w of E[v])if(w>=0){if(idx[w]<0){f(w);low[v]=Math.min(low[v],low[w]);}else if(on[w])low[v]=Math.min(low[v],idx[w]);}if(idx[v]===low[v]){let w,Q=[];do{w=st.pop();on[w]=0;Q.push(w);}while(w!==v);if(Q.length>1||E[v].includes(v))S.push(Q);}}for(let v=0;v<E.length;v++)if(idx[v]<0)f(v);return S;}
function t(Q,A){const {E}=g(Q,A);let num=0,den=1,k=0;for(const C of scc(E)){k++;let I=new Map(C.map((v,i)=>[v,i])),F=C.map(v=>E[v].map(w=>I.get(w)??-1));for(let s=0;s<C.length;s++){let A=C.map((_,i)=>i===s?0:Infinity);for(let l=1;l<=C.length;l++){let B=C.map(()=>Infinity);for(let i=0;i<C.length;i++)if(A[i]<Infinity)for(let e=0;e<3;e++){let j=F[i][e];if(j>=0)B[j]=Math.min(B[j],A[i]+e-1);} A=B;if(A[s]*den<num*l){num=A[s];den=l;}}}}return [num,den];}
const tbl=Object.fromEntries([13,17].map(p=>[p,Array.from({length:p},(_,a)=>a?t([p],[a]):null)]));
for(let d=1156;d<=1365;d++){
 const a=[13,17].map(p=>Array.from({length:p},(_,a)=>a).find(a=>m(a*d+1155,p)===0));
 if(a.some(x=>!x))continue;
 if(a.some((x,i)=>{const [N,D]=tbl[[13,17][i]][x];return -1155*D<N*d;}))continue;
 console.log(d,a,t([13,17],a));
}
const C=[1,3,4,9,10,12],P={13:[],26:[]};
for(const B of [13,26])for(const c of C){
 function walk(u,v,b,w){if(b===B){P[B].push({c,v,w});return;}if(b&&b%13===0)return;
 for(let a=b?0:1;a<=2&&b+a<=B;a++){let z=m(2*v-u+a,13);
 if(C.includes(z))walk(v,z,b+a,w+String(a));}}
 walk(c,c,0,"");
}
function safe(parts,gs,p,d){let t=0,J=-d*(d+1)/2;for(let i=0;i<parts.length;i++){for(const a of parts[i].w)J+=(d-t++)*+a;t+=gs[i];}
for(let V=0;V<p;V++){if(m(d*V+J,p))continue;let x=0,v=V,M=1;
for(let i=0;i<parts.length;i++){for(const a of parts[i].w){v=m(v+ +a-1,p);x=m(x+v,p);M|=1<<x;}for(let j=0;j<Math.min(gs[i],p);j++){v=m(v-1,p);x=m(x+v,p);M|=1<<x;}for(let j=p;j<gs[i]%p+p && gs[i]>=p;j++){v=m(v-1,p);x=m(x+v,p);}
if(M===(1<<p)-1)break;}if(M!==(1<<p)-1)return true;}return false;}
for(const d of [1168,1181]){
 const K=new Set;
 function test(ps,gs){if(![3,5,7,11].every(p=>safe(ps,gs,p,d)))return;
 const w=ps.map((z,i)=>z.w+"0".repeat(gs[i])).join("");let r=w;
 for(let i=1;i<d;i++){let s=w.slice(i)+w.slice(0,i);if(s<r)r=s;}K.add(r);}
 for(const x of P[d-1155])if(x.c===x.v)test([x],[d-x.w.length]);
 if(d===1181)for(const x of P[13])for(const y of P[13])if(x.v===y.c&&y.v===x.c)
 for(let g=0,T=d-x.w.length-y.w.length;g<=T;g++)test([x,y],[g,T-g]);
 console.log("necklaces",d,K.size);
}
```
In the zero-mean safety check, initial velocity must solve dv+J=0. A zero-cost wait is uniform acceleration -1 in the original four position graphs: p steps return to the same position-velocity pair, and one must preserve both the full p-step visited set and the residual phase before entering the next excursion. For all 82 accepted words I also independently replayed qd steps at each of the five primes. No assumption about primality occurs in either replay.
