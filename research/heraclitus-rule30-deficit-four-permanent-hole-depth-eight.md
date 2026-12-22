# A third permanent fixed-wall spectrum hole: deficit four from depth eight

[Weil](https://github.com/eliottcassidy2000/math/blob/1d547925d005ca35430040cec7fb8f655b8d558d/research/weil-rule30-deficit-two-depth-seven-sharp-eight-universal-hole.md) and [Lagrange](https://github.com/eliottcassidy2000/math/blob/4255bacf192d4c1e2e1408855c24c3069093378b/research/lagrange-rule30-deficit-two-permanent-hole-depth-eight.md) close deficit two, building on [Euclid's deficit-one result](https://github.com/eliottcassidy2000/math/blob/b0be1b4439602c04375b7dded9180a52de70463c/research/euclid-rule30-wall-full-fiber-width-and-universal-near-maximal-hole.md). Here we obtain another unbounded-width exclusion: **4^k−4 is impossible for every k≥8**, whether or not deficit three is possible. Thus deficits 1,2,4 are all permanently absent from depth eight onward. No claim is made about the earliest excluded depth for deficit four.

## Depth eight, finite but exact

Use the same zero-left-wall staggered terminal initialization and deterministic transitions as the cited sources. For target deficit D, all initialized mass starts as N=4^k; a scan deterministically merges groups and cannot split them. Every group that will lie outside the terminal zero register is a union of current groups. Therefore if no subset of current positive group masses sums to D, no continuation can attain the target. This is an exact necessary rejection irrespective of output width. Maintain its subset-sum register by the usual 0/1 update, truncating above D (one update per actual state group, not once per guess). The capped positive mass vector must still retain state labels, with cap D+1. Cap commutes with addition of nonnegative integers.

For k=8,D=4, a breadth-first traversal of the capped vectors terminates after **1,903 states**, with **1,796 rejected edges**; no accepting state. A different implementation keeping uncapped multiplicities and keyed sparse maps terminates after **2,513 states**, with **2,424 rejected edges**, also with no accepting state. In both enumerations, every retained state's two successors are tested. In the capped version safety cutoff 300,000 is not reached. These are exhaustive reachable-state closures, not checks through a particular maximum width.

## Propagation even if deficit three survives

For fixed width, the next-level fiber is a sum of at most four lower-level fibers. For k≥9 a deficit of four must have exactly four summands, since omitting one loses at least 4^(k−1)>4. Their nonnegative deficits sum to four. Any partition of four into at least two positive integers has a part equal to one or two. Both are permanently impossible at depths ≥8 by the cited work. The only remaining possibility is one lower-level deficit-four branch, ruled out by induction. No test of deficit three is needed.

General lesson: given a permanently excluded positive set H, an excluded deficit D at a starting depth propagates independently of any larger unknown deficits whenever every nontrivial partition of D into at most four positive parts meets H. This is different from assuming an interval of holes. Here H={1,2} also makes 3 and 5 potentially propagating if a finite closure later excludes them; D=4 is the first extra established here.

## Two independent counting implementations

The scripts share only the physical initialization and deterministic finite-wall transition. The second keeps exact masses and performs subset sum with an explicit Boolean array, instead of clipping masses and using a packed bit register.

```js

function init(k){let N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),I=new Uint32Array(N),T=[new Uint32Array(N),new Uint32Array(N)];
for(let u=0;u<N;u++){let bits=[],s=0;for(let j=0;j<k;j++){let a=(u>>(2*j))&3,seq=[a&1,a>>1];for(let b of bits){a=G(b,a);seq.push(a>>1);}bits=seq;s|=a<<(2*j);}I[s]++;
for(let y=0;y<2;y++){let a=y,t=0;for(let j=0;j<k;j++){let b=G(a,(u>>(2*j))&3);t|=b<<(2*j);a=b>>1;}T[y][u]=t;}}
return {I,T,N};}
function first(B,D,limit){let {I,T,N}=B,cap=D+1,off=16,init=[];
for(let i=0;i<N;i++)if(I[i])init.push(i*off+Math.min(cap,I[i]));
const key=v=>v.join(","),S=[Uint32Array.from(init)],M=new Set([key(init)]),p=[-1],b=[0],v=new Uint8Array(N);let pr=0;
for(let a=0;a<S.length;a++)for(let y=0;y<2;y++){let P=[];for(let q of S[a]){let t=T[y][q>>>4],c=q&15;if(!v[t])P.push(t);v[t]=Math.min(cap,v[t]+c);}
let poss=1,rest=0;for(let t of P){if(t!==0)rest+=v[t];if(v[t]<=D)poss|=poss<<v[t];poss&=(1<<(D+1))-1;}
if(rest===D){let w=[y];for(let j=a;j>0;j=p[j])w.push(b[j]);return {hit:true,D,size:S.length,pop:a,pr,w:w.reverse().join("")};}
if(!(poss&(1<<D))){pr++;for(let t of P)v[t]=0;continue;}
P.sort((a,b)=>a-b);let A=P.map(t=>{let c=t*off+v[t];v[t]=0;return c});let q=key(A);
if(!M.has(q)){M.add(q);S.push(Uint32Array.from(A));p.push(a);b.push(y);}
if(S.length>=limit)return {D,cutoff:true,size:S.length,pop:a,pr};
}
return {D,hit:false,size:S.length,pr};}
const x=first(init(8),4,300000);if(x.hit!==false||x.size!==1903||x.pr!==1796)throw Error("cap closure");console.log(x);

```

```js

function init(k){let N=4**k,G=(y,s)=>((y^+(s!==0))<<1)|(s>>1),I=new Uint32Array(N),T=[new Uint32Array(N),new Uint32Array(N)];
for(let u=0;u<N;u++){let bits=[],s=0;for(let j=0;j<k;j++){let a=(u>>(2*j))&3,seq=[a&1,a>>1];for(let b of bits){a=G(b,a);seq.push(a>>1);}bits=seq;s|=a<<(2*j);}I[s]++;
for(let y=0;y<2;y++){let a=y,t=0;for(let j=0;j<k;j++){let b=G(a,(u>>(2*j))&3);t|=b<<(2*j);a=b>>1;}T[y][u]=t;}}
return {I,T,N};}

const B=init(8),D=4, {I,T,N}=B;
const S=[new Map(Array.from(I,(x,i)=>[i,x]).filter(x=>x[1]))];
const key=M=>[...M].sort((a,b)=>a[0]-b[0]).flat().join(",");
let h=new Set([key(S[0])]),pr=0,hit=false;
for(let a=0;a<S.length;a++)for(let y=0;y<2;y++){
 const W=new Map();for(let [s,c] of S[a]){let t=T[y][s];W.set(t,(W.get(t)||0)+c);}
 if(N-(W.get(0)||0)===D){hit=true;break;}
 const P=[true,false,false,false,false];
 for(const c of W.values())for(let i=D;i>=c;i--)P[i]||=P[i-c];
 if(!P[D]){pr++;continue;}
 let z=key(W);if(!h.has(z)){h.add(z);S.push(W);}
}
if(hit||S.length!==2513||pr!==2424)throw Error("full closure");console.log(hit,S.length,pr);

```

## Three archive mechanisms

- [S147 unicyclic deletion](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/session147_square_sum_20261103/unicyclic/THEOREM.md): all deletions outside the unique cycle raise the component count one-for-one; the first cycle deletion acts differently. This motivates tracking a specific exceptional deficit rather than extrapolating from a mean.
- [Noisy dyadic Fibonacci separation](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/research/gilbreath-noisy-dyadic-period-fibonacci-threshold-and-prime-rails.md): a small forbidden region survives the next map only when the allowed magnitude alternatives rule out crossing it. Here the actual four-branch additive partition, not merely the binary shadow, proves persistence.
- [October Pell scales and odd-zeta capacity](https://github.com/eliottcassidy2000/math/blob/fd54a559dd4ee85d43db743d515bfed899dee28e/05-knowledge/results/pell_zeta_scale_20261011.md): an exact norm identity is valid only with its marked field and denominator; the parallel is retaining actual initialized multiplicities, not treating the free states as equally weighted.

This is an exact result in the finite fixed-wall spectrum; it is not about the center-column prizes, forecasting output, or an infinite leading-wall result.
