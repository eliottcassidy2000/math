# Width-four leakage for genuine ternary backgrounds: first-odd absorption and a robust exponential tail
2026-12-22. Extends the binary strip result of [Hadamard](https://github.com/eliottcassidy2000/math/blob/22e1eeff6e6aa50ae8a83037a355c621faa05e64/research/hadamard-gilbreath-width-four-binary-receipt-drift-exponential-tail.md), Euclid and Neményi to actual background entries in {0,1,2}, rather than independently chosen ternary axis receipts. Still fixed width four, not a solution of Gilbreath or the general geometric model.

**Theorem.** Place one arbitrary nonnegative integer spike H, four arbitrary raw values in {0,1,2} on its left, and a right tape of raw values in {0,1,2}. At every right reveal, conditional on the whole previous tape and left data, assume the probability of raw value 1 lies in [1/3,2/3]. No other independence or uniformity is necessary. Then for universal constants C,C₀,
Pr(max_{0≤b≤n, b=4 mod8} h(4,b)≥y+C₀) ≤ C(n+1)2^(−y).
In particular uniform iid ternary raw tapes satisfy the hypothesis. The result is uniform in the finite spike H.

## Actual ternary receipt language
Lemma: every difference cone with raw entries in {0,1,2} and at least one raw odd entry has apex in {0,1}. Induct on cone length. If both proper parent cones contain an odd entry, both apices are binary. If only one contains an odd entry, there is exactly one odd raw entry and it is at the exclusive outer boundary. Its parent's parity is one (the endpoint coefficient in Pascal's formula is one), so its binary apex is 1; the other parent is even and in {0,2}, yielding difference 1. The base case is a singleton. Thus in the side-only prefix apex receipts c_b, all entries are 0 or 2 UNTIL the first raw 1, the receipt then is 1, and all subsequent receipts are binary. The first 1's time is the same in both tapes. Conversely every binary suffix is feasible in parity: the fresh endpoint coefficient is one, so by choosing the parity of the new raw input one chooses the next receipt. The post-first-odd conditional receipt probabilities of one are in [1/3,2/3], even after fixing all past magnitudes.

A useful exact obstruction: independent ternary controls falsely predict width-four drift 3/8 (cycle 21000120, initial lower state (2,4,6), see verifier below); this cycle is not a realizable actual apex language because it contains a 2 after a 1. The elementary lemma is a complete high-bit rank statement on the rooted prefix: if the raw parity word begins with k zeros before its first one, then k high-bit coordinates are independent and recoverable via Pascal on that initial all-even segment, and EVERY later high-bit receipt is identically zero. Under uniform parity of a length-n tape, expected rank is 1−2^(−n). This is a concrete quotient-erasure mechanism, not a claim for larger alphabets.

## Three-coordinate graph and exact certificates
Follow Neményi's formal signed spike chart: for Lucas-active (a & b)=0 cells write value H−S_b−v_a, with S_b=Σ_{i≤b} c_i; for inactive cells v_a is the height itself. v_0=0. At initial b=0, v_a=c_left,1+...+c_left,a. When new right receipt is c, let p=1[((a−1)&b)=0], q=1[(a&(b−1))=0]. The update gives
- both active: w_a=|w_{a−1}−v_a+c|;
- both inactive: w_a=|w_{a−1}−v_a|;
- p only: w_a=w_{a−1}+v_a;
- q only: w_a=v_a−c+w_{a−1}.

Allowing all 27 possible left triples in {0,1,2}³ and all right controls c∈{0,1,2} in the lower three coordinates, the reachable graph has 299 phase states, values in [0,6]. This deliberately overapproximates actual tapes, and is closed under any changes of receipt alphabet. For v₄>10 the upper coordinate changes additively v₄↦v₄+d; d depends on lower state and c and is in [−8,6]. In general |w₄|≤|v₄|+8 and v₄≥−32 because there are at most four successive active mixed steps between nonnegative inactive columns. The initial v₄≤8.

Certificate A (startup): with c∈{0,2} only, a bounded integer potential V in [0,104] satisfies 8d−2≤V(next)−V(now), on ALL 299 states. Thus over each high excursion before first odd the growth is ≤length/4+13. Entering a high excursion from a lower coordinate costs at most 40, so v₄ at the end of a length-L startup is ≤53+L/4, regardless of the actual even receipts.

Certificate B (post-first-odd): for conditional binary receipt bias in [1/3,2/3], the worst conditional tilted expectation of 2^(Σ d) across 96 steps is <4/5 uniformly from every one of the 299 lower states. This is a robust maximum over all adaptive choices of the receipt bias, not just a fixed coin. The exact ratio is approximately .7988294692114193. It is computed by integer recursion since a one-step worst expectation of two possible values x,y is max(2x+y,x+2y)/3. The following complete verifier uses BigInt for the tilted certificate.

```js
function step(v,b,c){let w=[0];for(let a=1;a<v.length;a++){let p=((a-1)&b)==0,q=(a&(b-1))==0;if(p&&q)w.push(Math.abs(w[a-1]-v[a]+c));else if(!p&&!q)w.push(Math.abs(w[a-1]-v[a]));else if(p)w.push(w[a-1]+v[a]);else w.push(v[a]-c+w[a-1])}return w}function graph(B){let states=[],map=new Map(),edges=[];function add(b,v){let k=b+':'+v.join();if(!map.has(k)){map.set(k,states.length);states.push({b,v})}return map.get(k)}for(let a=0;a<=B;a++)for(let b=0;b<=B;b++)for(let c=0;c<=B;c++)add(0,[0,a,a+b,a+b+c]);for(let i=0;i<states.length;i++){if(states.length>2e6)throw Error('too many');let {b,v}=states[i],z=(b+1)%8||8;edges[i]=[];for(let c=0;c<=B;c++){let w=step(v,z,c),j=add(z%8,w),dw=step([...v,100000],z,c)[4]-100000;edges[i].push({j,dw,c})}}return {states,edges}}
let {states,edges}=graph(2);
if(states.length!==299)throw Error('state count');
for(let s of states)if(s.v.some(x=>x<0||x>6))throw Error('lower range');
for(let es of edges)for(let e of es)if(e.dw < -8 || e.dw > 6)throw Error('increment');
let V=new Int32Array(states.length),changed=true,round=0;
while(changed&&round++<states.length){
 changed=false;
 for(let i=0;i<states.length;i++)for(let {j,dw,c} of edges[i])
  if(c!==1&&V[j]<V[i]+8*dw-2){V[j]=V[i]+8*dw-2;changed=true;}
}
if(changed||Math.max(...V)!==104)throw Error('startup certificate');
for(let i=0;i<states.length;i++)for(let {j,dw,c} of edges[i])
 if(c!==1&&8*dw-2>V[j]-V[i])throw Error('potential');
let A=states.map(()=>1n);
for(let u=0;u<96;u++){
 A=edges.map(es=>{
  let x=(1n<<BigInt(es[0].dw+8))*A[es[0].j];
  let y=(1n<<BigInt(es[1].dw+8))*A[es[1].j];
  return x>y?2n*x+y:x+2n*y;
 });
}
let num=A.reduce((x,y)=>x>y?x:y,0n),den=768n**96n;
if(5n*num>=4n*den)throw Error('robust contraction');
```

## Convert to actual finite-height probability
Let L be the number of initial right raw evens. The stipulated conditional odd probability gives Pr(L≥k)≤(2/3)^k. Hence E 2^(L/4) is bounded: (2/3)2^(1/4)<1. Certificate A accounts for the startup even WITHOUT assumptions on its even magnitudes. The first odd transition costs at most a universal additive constant to v₄, so E 2^(v₄ at the first odd) is bounded. The same argument applies to a startup truncated at any prescribed horizon.

Begin post-startup blocks of length 96 at the first odd receipt. At any block start with v₄>10+8·96 the whole block stays in the additive regime, and certificate B gives conditional contraction of E 2^v₄ by 4/5. Below that threshold the absolute value at the end of a block is at most a universal constant; thus E 2^v₄ stays bounded by iterating the affine contraction. Intermediate finitely many steps cost at most a fixed factor. Conditioning on the first-odd stopping time and past, the bound is linear in 1+2^(v₄ at startup); integrating proves uniform E 2^v₄ at every column. Union bound gives Pr(max v₄≥y)≤C(n+1)2^(−y).

On the event max v₄≤y, all formal inactive heights are ≤max(y,6); formal active relative deficits are between −32 and max(y,6). Until H−S_b drops below max(y,6)+1, all formal active values are nonnegative, so the formal chart agrees with the actual folds by induction. At the first such crossing the preceding value H−S_{b−1} is ≤max(y,6)+2 (each c≤2). The entire actual strip in that preceding column is then ≤max(y,6)+34. The right boundary and all later rows preserve this maximum by the absolute-difference max principle. If H initially below the threshold this is immediate. This proves the announced finite-H tail with a universal C₀. In particular the apparent stochastic stability of the binary strip is not an artifact of independently assigned binary centers: the three-symbol actual language reduces to that channel at a random first-hit time.

## Historical transfers
- [March lossless/lossy/crystallizing trichotomy](https://github.com/eliottcassidy2000/math/commit/00e07a89c3fa2883178be7dc1b870135d2ec9371): here a literal ternary mechanism distinguishes reversible Pascal parity from the irreversible loss of the even high-bit register at the first odd.
- [July binary forms weight-zero projection and pair reduction](https://github.com/eliottcassidy2000/math/commit/a16263c1287556eb5a4877b8e673229e22aedb3a): split even/odd lanes and eliminate redundant magnitude directions before charging the moment; no equivalence with its representation-theoretic conjecture is asserted.
- [March dual-eight orthogonal/diagonal prediction codec](https://github.com/eliottcassidy2000/math/commit/968d10d406de7fece3d21ab5c29fdc8698d7af99): condition on the actual full past and retain the phase rather than a single averaged predictor. The robust tilted recursion pays every conditional innovation and does not assume independent apex receipts.

Next mathematical target: cap-three and cap-four actual receipt languages, where the first odd no longer annihilates the entire high lane; or a width-growing bound. Neither is furnished by the present result.
