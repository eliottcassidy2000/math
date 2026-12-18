# A 1,023-site trace gate: exact 15/67 path rate and a 47-step cooling certificate

The [first-drop recurrence bound](https://github.com/eliottcassidy2000/math/blob/036ebd3d94f30adb700dc0955e78b8647c347a25/research/gilbreath-periodic-gate-linear-complexity-sharp-first-drop.md) guarantees a drop every ten double steps for a degree-ten primitive trace gate. The [periodic path method](https://github.com/eliottcassidy2000/math/blob/ae7bdcf9d0875fe64a3ca9e6d9297c56131e03f1/research/littlewood-gilbreath-periodic-gate-exact-path-rates.md) can do better without expanding a 1,023-site gate through its whole time period. For the explicit trace gate below, every backward path pays asymptotically at least **15 active gates per 67 double steps**, and the rate is exact for the path bound. All odd lanes starting with height at most 10 cool by double step **47**, instead of the recurrence guarantee of 90. The first mandatory visit is still at step ten. These are gate-model certificates, not claims about the actual primes or the optimal nonlinear cooling time.

## Quotient the spacetime graph by the single field phase

Let α be the residue of X in F₂[X]/(X^10+X³+1), and let N=1023. Multiplication by α walks through all N nonzero residues (the replay verifies this directly from the polynomial); this also verifies that the quotient is a field and α primitive. Put γ=1+α. The trace gate at position j and double time t is Tr(β α^j γ^t) for β≠0. At the odd-lane node (j,t), t≥1, the controlling gate is Tr(β α^j γ^(t−1)). The two predecessors now have controlling phase obtained by multiplying by γ⁻¹ or αγ⁻¹. Thus the entire backward path problem reduces to N phase exponents i, with arrows

    i → i+946 or i+947 mod 1023, cost w(i)=Tr(α^i) in {0,1}.

No assumption on the height lane is needed. For odd inputs u,v and gate a∈{0,1}, the next height is ||u−a|−|v−a||≤max(1,max(u,v)−a): for a=0 this is immediate; for a=1 and both positive it is |u−v|, and when one is zero it is |max(u,v)−2|. Iterate by taking the cheapest path in the backward cone. If all t-step paths pay at least M−1, every height starting at most M is at most one by time t.

## Integer rate certificate and exact finite hitting times

The displayed program produces an integer potential P on exponents, verifies span(P)=161 and on both arrows verifies

    P(v) − P(u) ≤ 67 w(u) − 15.

Summation over a path forces its cost to be at least ceil((15t−161)/67). The program also verifies one directed cycle of length 67 with total weight 15. The certificate proves the exact asymptotic minimum, without relying on numerical eigenvalues or an optimizer's claimed optimum. In particular, for M≥2 the cooling bound is at most the smaller of 10(M−1) and ceil((67(M−2)+162)/15).

For the exact finite path guarantee, start all dynamic-program values at zero and iterate D_(t+1)(i)=w(i)+min(D_t(i+946),D_t(i+947)). All starting phases occur at every time by spatial translation. The first times at which the minimum cost reaches 1,2,…,10 are

    10,15,19,25,28,33,38,43,47,50.

These are exact for this path test; different paths can use incompatible maximizing heights, so the nonlinear dynamics can cool sooner. The degree-ten recurrence result still gives the sharp first **height drop** on the appropriate isolated-peak phase.

```js
const N=1023, Q=1024, poly=1033; // X^10+X^3+1
const e=[], log=new Int16Array(Q).fill(-1);
for(let x=1;log[x]<0;x=(x<<1)^((x&512)?poly:0)){log[x]=e.length;e.push(x);}
if(e.length!==N||log[0]!==-1)throw Error("not primitive");
const p=(N-log[3])%N,q=(p+1)%N;
if(p!==946||q!==947)throw Error("wrong clock");
const W=e.map((_,i)=>{let z=0;for(let j=0;j<10;j++,i=2*i%N)z^=e[i];if(z>1)throw Error("trace");return z;});
const next=i=>[(i+p)%N,(i+q)%N];
const P=new Int32Array(N);
for(let j=0;j<N;j++){let changed=false;
 for(let u=0;u<N;u++)for(let v of next(u))if(P[v]>P[u]+67*W[u]-15){
  P[v]=P[u]+67*W[u]-15;changed=true;
 }
 if(!changed)break;
}
for(let u=0;u<N;u++)for(let v of next(u))if(P[v]>P[u]+67*W[u]-15)throw Error("potential");
if(Math.max(...P)-Math.min(...P)!==161)throw Error("span");
const C=[1,948,872,795,719,643,567,491,415,339,262,185,109,32,979,903,827,751,675,599,523,447,371,294,218,142,66,1012,936,860,784,708,631,554,477,400,324,248,172,95,18,964,888,812,736,659,582,506,429,352,276,200,124,48,995,919,843,766,690,614,537,460,383,306,229,153,77];
if(C.length!==67||new Set(C).size!==67||C.reduce((s,x)=>s+W[x],0)!==15||
   C.some((u,i)=>!next(u).includes(C[(i+1)%67])))throw Error("critical cycle");
let D=new Int16Array(N), got=[];
for(let t=1;t<=50;t++){
 D=Int16Array.from(D,(_,i)=>W[i]+Math.min(D[(i+p)%N],D[(i+q)%N]));
 if(Math.min(...D)>got.length)got.push(t);
}
if(got.join()!=="10,15,19,25,28,33,38,43,47,50")throw Error("hitting times");
```

The [fivefold spherical-memory register](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-cycle-observations/README.md) and the [marked Mersenne seam transport](https://github.com/eliottcassidy2000/math/blob/f18a2fa7525698db5e82b69ead2624a1882401c5/research/littlewood-mersenne-unmarked-seam-holonomy.md) both distinguish a physical one-step lift from a smaller cycle ledger. Here the reduction is exact because both space and time act by multiplication on the **same** phase. The potential is a finite integer witness for all future times in this synthetic model, not a claim that a prime-derived binary lane lies on this finite orbit.
