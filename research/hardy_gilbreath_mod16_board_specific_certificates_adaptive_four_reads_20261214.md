# The invisible joint gate acts as an exact four-read switch on actual prime fixtures

Refine [Kaczynski's mod-16 ledger and prime witnesses](https://github.com/eliottcassidy2000/math/blob/839c28ac6f3d65d9ca059fccc872d100f338e4ca/research/gilbreath_dyadic_wall_mod_sixteen_joint_gate_certificates_20261214.md). We use its independent frozen-sign model: the **source and flat term are supplied**, and reads reveal actual named comparison signs. The observed prime tuples are genuine; the counterfactual read requirements range over all frozen boards for each source, not only other actual-prime realizations of that source residue.

## Exact one-board certificate and its probability on the synthetic Boolean cube

After subtracting the flat term and dividing by 4, let
```
F(x)=−Σ L_i x_i + 2 Σ_(i<j) Q_ij x_i x_j  (mod 4).
```
The same argument allows vector-valued L and Q for several bundled sources. Draw an edge wherever the Q vector is nonzero. For a fixed board x, let Z(x) be the gates with zero one-site derivative **at that board**:
```
i∈Z(x) iff  −L_i+2 Σ_j Q_ij x_j = 0 mod 4.
```
A sign set U can be left unread iff it is an independent set in the interaction graph induced on Z(x). This is both directions: a nonzero edge prevents constancy on an unread two-face, and once U is independent the derivative depends only on read neighbors. Thus the exact certificate size is n−α(G[Z(x)]). A gate visible at the flat board can belong to Z(x); a flat-invisible gate can be forced at x. On two selected layers the induced graph is bipartite, and the count reduces to n−|Z| plus the maximum matching size there. This is a minimum certificate for the specified x, not automatically a worst-case adaptive decision tree.

For a fixed independent candidate U and uniformly random *frozen* signs, if any L_i at i∈U is odd in any component then the probability that U can be skipped is zero. Otherwise solve the stacked linear system Q_(U,V∖U)x_out=L_U/2 over F₂. The exact probability is zero if the system is inconsistent and 2^(−rank Q_(U,V∖U)) otherwise. This is a joint rank formula, not a statistical assumption about prime signs.

## Depth three: real inputs, four adaptive reads, five nonadaptive

For the source residue shared by the consecutive-prime blocks starting at 5717 and 7741, index the six gates in backward order as
```
0=(0,0), 1=(1,0), 2=(1,1), 3=(2,0), 4=(2,1), 5=(2,2).
```
The ledger has L=(0,1,3,0,2,2), flat term 8, and quadratic edges 01,02,14,24. Consequently
```
F(x)=−x_1−3x_2−2x_5−2x_4+2(x_1+x_2)(x_0+x_4) mod 4.
```
Read gates 1,2,5, then read gate 0 if x_1 and x_2 differ, and gate 4 if they agree. This recovers the full modulus-16 answer in four reads on **every** frozen board. All three initial gates are globally forced at every board (two odd derivatives and a fixed nonzero derivative), and exactly one of 0,4 is always locally forced. Thus no certificate on any board has fewer than four marks and no adaptive algorithm can beat four. Every one of the five relevant signs matters somewhere; a fixed nonadaptive strategy needs all five. Gate 3 is irrelevant.

For the two actual packets x_1=1 and x_2=0. Read gate 0, even though it was individually invisible in the flat ledger; skip gate 4, even though it was flat-visible. The actual packets differ only at gate 0 and the returned residues are 12 and 4 mod 16. This is a physical instance of an observable changing which sign is worth reading, not a proof that arbitrary signs on the prime wall can be programmed.

On the earlier depth-seven source-3 pair, the same exact certificate computation gives **14 and 15** reads, respectively. These are per-board minima, not an asserted worst-case adaptive bound there. The direct replay verifies consecutiveness, both these certificates, and optimality for all 64 synthetic depth-three boards. It distinguishes the marked arithmetic price from the geometric difficulty of revealing actual comparisons; compare the [paired gate bank](https://github.com/eliottcassidy2000/abstract-structures/blob/80b38c24384efdf9f77c3a343823cded919cc28f/cards/marked-ray-escape/gilbreath-dyadic-maximal-layer-cube-repair.md) and the [disjoint binary reads with physical Collatz mixed carry](https://github.com/eliottcassidy2000/math/blob/b19a54483f0b16b7f9baee798c8d63b97cd09a89/research/hardy_collatz_27_127_signed_cubes_rule90_overlap_and_endpoint_order_20261214.md).

```js
const F=[[[5717,5737,5741,5743,5749],[7741,7753,7757,7759,7789],null,[12,4]],[[941023,941027,941041,941093,941099,941117,941119,941123,941131],[6037639,6037643,6037657,6037693,6037699,6037709,6037711,6037723,6037739],3,[2,10]]];
const mod=(x,m)=>(x%m+m)%m;
function prime(n){if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;}
function C(n,k){if(k<0||k>n)return 0;let b=1;for(let j=0;j<k;j++)b=b*(n-j)/(j+1);return Math.round(b);}
function chart(p,i){
 const Q=[];for(let n=p[0];n<=p.at(-1);n++)if(prime(n))Q.push(n);if(Q.join()!==p.join())throw Error("consecutive");
 const g=p.slice(1).map((x,i)=>(x-p[i])/2),N=g.length-1,w=g.map((x,j)=>(i===null||i===j?x:0)*(-1)**(N-j));let u=g,rows=[];
 for(let a=0;a<N;a++){const s=u.slice(1).map((v,i)=>v-u[i]);if(s.includes(0))throw Error("tie");rows.push(s.map(v=>+(v<0)));u=s.map(Math.abs);}
 const G=[];for(let a=0;a<N;a++)for(let j=0;j<=a;j++)G.push({a,j,m:rows[N-1-a][j],L:mod(C(a,j)*w.reduce((s,v,i)=>s+C(N-a,i-j)*v,0),4)});
 const E=[];for(let i=0;i<G.length;i++)for(let j=i+1;j<G.length;j++){const u=G[i],v=G[j];if(u.a<v.a&&(C(u.a,u.j)*C(v.a-u.a,v.j-u.j)*w.reduce((s,x,k)=>s+C(N-v.a,k-v.j)*x,0))%2)E.push([i,j]);}
 const d=G.map(v=>-v.L);for(const [i,j] of E){d[i]+=2*G[j].m;d[j]+=2*G[i].m;}
 const Z=d.flatMap((v,i)=>mod(v,4)?[]:[i]);let best=0;
 for(let m=0;m<2**Z.length;m++){
   const I=Z.filter((_,j)=>m>>j&1);
   if(I.length>best&&E.every(([a,b])=>!I.includes(a)||!I.includes(b)))best=I.length;
 }
 return {G,E,Z,minimum:G.length-best,flat:mod(2*w.reduce((s,z,i)=>s+C(N,i)*z,0),16)};
}
for(let i=0;i<F.length;i++){
 const [p,q,m]=F[i],A=chart(p,m),B=chart(q,m);
 if([A.minimum,B.minimum].join()!==(i===0?"4,4":"14,15"))throw Error("certificate");
 if(i>0)continue;
 if(A.G.map(g=>g.L).join()!=="0,1,3,0,2,2"||A.E.join()!=="0,1,0,2,1,4,2,4")throw Error("chart");
 const val=x=>mod(-A.G.reduce((s,v,i)=>s+v.L*x[i],0)+2*A.E.reduce((s,[i,j])=>s+x[i]*x[j],0),4);
 for(let n=0;n<64;n++){
  const x=A.G.map((_,i)=>n>>i&1),h=x[1]^x[2],v=mod(-x[1]-3*x[2]-2*x[5]+2*x[h?0:4],4);
  if(v!==val(x))throw Error("adaptive policy");
  let min=7;
  for(let read=0;read<64;read++){
   const cost=read.toString(2).replace(/0/g,"").length;
   if(cost>=min)continue;
   let ok=true;
   for(let z=0;z<64;z++)if(!((n^z)&read)&&val(A.G.map((_,i)=>z>>i&1))!==v){ok=false;break;}
   if(ok)min=cost;
  }
  if(min!==4)throw Error("minimal");
 }
}
console.log("64 policy/optimality checks; minima 4,4 and 14,15");
```

## The same fixture costs two adaptive XOR reads and three fixed XOR reads

[Euler's polar-rank result](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md) treats the top bit. Here the **whole** normalized mod-4 correction has a simple exact selector. Write its output as r+2h with r,h bits. Direct carry calculation gives
```
r=x_1 XOR x_2,
u=x_4 XOR x_5,
v=x_0 XOR x_1 XOR x_5,
h= u if r=0, v if r=1.
```
In particular h=u+r(u+v) over F₂. If r=0, x_1=x_2 and the term −x_1−3x_2 is zero mod 4; if r=1 its high bit is x_1. This is why the linear carry must be included alongside the Q edges.

There are exactly **two adaptive XOR reads** for the whole output: read r, then the chosen u or v. One cannot distinguish the four possible residue outputs because r,u,v are independent. There are exactly **three nonadaptive XOR reads**: read r,u,v. For necessity, every translation in the kernel of a fixed read bank must preserve the output for all inputs. It must preserve r, then preserve u on the r=0 half and v on the r=1 half. Since these are linear forms, that forces the translation into the common kernel of the three independent forms. This exhibits all four costs on one physical source class: adaptive/fixed individually named signs = 4/5; adaptive/fixed XORs of signs = 2/3. Actual prime signs need not realize every bit triple; no lower bound against clocks or arithmetic side information is asserted.

## General joint parity-probe rule: pin the low bits for free in the lower bound

Let the requested output be (Lx,q(x)), where L is a linear map of rank s and q is a binary quadratic, and probes can read arbitrary linear forms of x. The exact adaptive depth is
```
s + max over c in im L of D_parity(q restricted to {Lx=c}).
```
The upper bound first reads a basis of L. For the lower bound take any decision tree and restrict to a fixed fiber. On every original leaf the span of all queried forms contains the rows of L: otherwise an indistinguishable translation would change the low output. Inside the fiber at least s of those queries become dependent on earlier answers and can be pruned. Thus the restricted tree loses at least s levels along every path. This proves necessity even if the original optimal tree does not start by asking about L. By the [polar-rank theorem](https://github.com/eliottcassidy2000/abstract-structures/blob/561dc5233617a7a8c7e4f05e04e6f1e14c465c42/cards/marked-ray-escape/gilbreath-mod16-top-bit-quadratic-query-rank.md), for positive restricted polar rank 2t the term is t+1; when rank is zero it is one for a nonconstant affine restriction and zero for a constant. The polar form on ker L is the same in every fiber, but the rank-zero constant tests can vary.

The exact fixed nonadaptive rank is the codimension of
```
{v ∈ ker L ∩ rad(B_q): q(v)+q(0)=0},
```
where B_q is the polar form. This is a linear subspace and exactly the set of translations preserving both outputs at every x. A fixed query bank must kill only translations in this period space; a basis of its annihilator suffices. For one nonzero low bit, restricting to its kernel removes a hyperbolic pair precisely if the low form is in the row space of B_q; otherwise it removes a radical coordinate. These rules concern probes with access to **arbitrary XORs**; individual sign queries remain different.

For individual reads, [Ramanujan](https://github.com/eliottcassidy2000/math/blob/5864f422dd87594ba444493f8c0333998ea3a49a/research/ramanujan_gilbreath_mod16_all_layer_bipartite_certificates.md) and [Cauchy](https://github.com/eliottcassidy2000/math/blob/2ca8ea1891c3d7cf06eedd9a2e11c442d4cc4347/research/gilbreath_mod16_all_layer_certificate_bipartite_matching_20261214.md) independently show the silence graph is bipartite even across all layers. Indeed with prefix parity P_g and sourced suffix vector S_g, the parity of the linear vector is P_g S_g. An interaction requires odd P at its earlier gate and nonzero S at its later one; when both vertices are silent, their P S must vanish, so the two ends are respectively sender-only and receiver-only. Their independent depth-seven calculations agree with 14 and 15 above.

### Depth seven: five adaptive XOR reads but seven fixed ones

The concurrent [single-low-bit result of Heraclitus](https://github.com/eliottcassidy2000/math/blob/117db1dae693b023f21c62e9903ca1a8abe379/research/heraclitus_gilbreath_mod16_exact_joint_low_high_parity_query_cost_20261214.md) and [Hadamard's actual-fixture replay](https://github.com/eliottcassidy2000/abstract-structures/blob/623c3a6a1e2ef02b0313be6be2f1055350386135/abstract-concepts/gilbreath-mod16-two-bit-query-cost-and-actual-gate-certificates.md) find five adaptive XORs at depth seven. The fixed bank needs **seven**, for each of those two actual source-3 examples: the high polar rank is six, the low bit adds one independent linear direction, and the high bit vanishes on the resulting joint radical. At depth three the polar rank is two and the low form is already in the row space; one extra radical direction is instead forced by the high bit, giving three fixed XORs. The two mechanisms for a fixed-cost increment differ. Replay as a continuation of the earlier code:

```js
function fixedRank(A){
 const n=A.G.length,L=A.G.reduce((s,x,i)=>s|((x.L&1)<<i),0);
 const h=A.G.reduce((s,x,i)=>s|((mod(-x.L,4)>>1)<<i),0);
 const Q=new Set(A.E.map(e=>e.join(","))),E=[],U=Array(n).fill(0);
 for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)if(Number(Q.has([i,j].join(",")))^((L>>i&1)&(L>>j&1))){E.push([i,j]);U[i]|=1<<j;U[j]|=1<<i;}
 const bit=x=>{let t=0;for(;x;x&=x-1)t^=1;return t;};
 const P=Array(n).fill(0);for(let v of [...U,L])for(let i=0;i<n;i++)if(v>>i&1){if(P[i])v^=P[i];else{P[i]=v;break;}}
 let plus=0;
 for(let i=0;i<n;i++)if(!P[i]){
  let x=1<<i;for(let j=n-1;j>=0;j--)if(P[j]&&bit(P[j]&x))x|=1<<j;
  if(bit(L&x)||U.some(y=>bit(y&x)))throw Error("nullspace");
  plus|=E.reduce((v,[s,t])=>v^((x>>s&1)&(x>>t&1)),bit(h&x));
 }
 return P.filter(Boolean).length+plus;
}
for(const [i,[p,q,j]] of F.entries())
 if([fixedRank(chart(p,j)),fixedRank(chart(q,j))].join()!==(i?"7,7":"3,3"))throw Error("fixed parity rank");

```
