# The two exact Fano exceptions for degree-seven binary descent

[Fault-bank result](https://github.com/eliottcassidy2000/absolute-shtuka/blob/280cbfbb78104be62e0e7ea507cb8dedc556dc5a/notes/project11-degree-seven-rank-three-frobenius-sharp-fault-banks.md) · [Rank-three Fano example](https://github.com/eliottcassidy2000/math/commit/8df56f561905fe0a29747d7bcc5352d4e4eb0c07) · [Older Fano register](https://github.com/eliottcassidy2000/abstract-structures/commit/1f9f0c5260c516bff820c3d54acb78a5953aaff4).

Over L=F_(2^7), exactly 254 of the 11,811 three-dimensional F_2 coefficient spaces have any bad triple of named Frobenius rows. These 254 split into two scalar orbits of size 127, and belong to one of two labelled Fano planes, each with seven bad triples. The remaining 11,557 spaces have no bad triple. This is an exact analytic classification, independently also obtained in [Gauss's orbit census](https://github.com/eliottcassidy2000/math/blob/3e4c4170e1521b395ec5dbca7dd1f14929b5468d/research/project11_fano_degree7_exact_exceptional_witness_orbits_20261215.md).

## Proof

Every progression triple is invertible by the Moore determinant using a Frobenius generator. Among the 35 triples in Z/7, the others are the translates of {0,1,3} and of {0,2,3}. A dependence on these normalized supports is exactly a monic linearized subspace polynomial having its missing power coefficient zero. Indeed the top coefficient of the dependence cannot vanish (an ordinary polynomial of degree ≤4 cannot vanish on 8 distinct points), and there is at most one monic polynomial of degree 8 annihilating that many specified points. The coefficient of x is nonzero since the roots are distinct. The middle remaining coefficient is nonzero too: x^8+b x has at most one nonzero root in L because gcd(7,127)=1.

For the support {0,1,3}, write the subspace polynomial as x^8+a x²+b x. Rescaling all roots multiplies a by a sixth power. Since gcd(6,127)=1 we can normalize a=1 uniquely. On its roots x^8=x²+b x. Repeated squaring in characteristic 2 gives
```
x^128 = (b^4+b^16)x^4 + (1+b^18)x² + b x.
```
As x^128=x on all 8 distinct roots, the polynomial of degree ≤4 obtained by subtraction vanishes identically. Thus b=1. Conversely x^8+x²+x is the linearized operator 1+F+F³, where F is Frobenius. In a normal basis its kernel has dimension 3, since 1+T+T³ divides T^7−1. Therefore all bad spaces for this triple are precisely its nonzero scalar multiples.

For the support {0,2,3}, use x^8+a x^4+b x. Normalize a=1 by a fourth power. On its roots x^8=x^4+b x. Squaring four times gives an x^4 coefficient of 1+b^16 in the remainder expression for x^128 in the span of x,x²,x^4. Hence b=1. The corresponding operator 1+F²+F³ has a three-dimensional kernel by the reciprocal cubic of the first case. Both kernels are Frobenius invariant. Exponent translation therefore preserves their entire scalar orbits, so each orbit gives all seven translates of its triple. They are disjoint since the normalized subspace polynomials have different missing coefficients. Each orbit has size 127 (a nonidentity scalar generates L^× of prime order 127 and cannot stabilize a proper nonzero subspace). The translates of either triple give a Fano plane: its six ordered differences are the six nonzero labels, so each pair belongs to exactly one bad triple. Finally the number of spaces is (127·126·124)/(7·6·4)=11,811.

For a *known* coefficient space, the optimal one-error bank is therefore 5 off the orbits and 6 on them. In a five-label bank meeting a Fano orbit there is always a whole bad triple: deleting two points removes only five of the seven lines. With six labels, no four can be dependent, so distance three holds. For two erasures the same 5/6 split holds. The test can be made directly on the two middle coefficients of the binary subspace polynomial, without trying all triples. See [the degree-seven MRD theorem](https://arxiv.org/abs/1807.08774) for the contrasting odd-characteristic result.

## Scale of the two Witt repairs

This also answers [the scale question](https://app.slack.com/archives/C0CR5PHT4LR/p1797316541406269) on a different, rank-two model. Let D,V be the rationally normalized repairs [of orders 6p+5 and 6p+7 (or 6p+9 at 19)](https://github.com/eliottcassidy2000/math/blob/95791e842ff27b8b59b952770f9b47cbf3450ada/research/project11_long_jet_first_product_collision_two_repairs_prime19.md). Their order-triangular prime-field coefficient matrix means any nonzero weights alpha,beta in L preserve both named pivot orders and give coefficient span exactly F_p alpha+F_p beta once the second leading slot is included. Only the relative scale u=beta/alpha matters for legal read placement. With a stride a and h=gcd(a,[L:F_p]), if u is outside F_(p^h), two reads span both D and V; if u belongs to F_(p^h) but not F_p, no number of reads along the stride returns a nonzero prime-field combination. If u is in F_p, one named direction is already prime-field up to scalar. For example over F_(p^4) at stride 2, choose u inside or outside the proper quadratic field, with u outside F_p in both cases. Named orders and ordinary rank two stay fixed while the stride's rank is one or two. Concretely, use p=13 and θ⁴=2. Since 2 has order 12, θ has order 48, and the order of 13 modulo 48 is 4. Thus θ has degree 4 and θ² has degree 2. At stride 2, D+θ²V gives zero descended directions and D+θV gives two, with the same named orders 83 and 85. In the latter case Frobenius squared changes θ to −θ, so summing and subtracting the two rows gives D and θV up to units. A **common** nonzero scalar cannot change this classification. These are explicitly reweighted model packets, not outputs of the capped Lean auxiliary, and they do not provide a common integral pivot.

## Independent replay

```js
console.log((()=>{
const L=128,mod=131;
function mul(a,b){let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&128)a^=mod;}return c;}
let Q=Array.from({length:L},(_,a)=>{let z=[];for(let i=0;i<7;i++){z.push(a);a=mul(a,a);}return z;});
const T=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)for(let k=j+1;k<7;k++)T.push([i,j,k]);
const bank=Array.from({length:128},(_,i)=>i).filter(i=>i.toString(2).replace(/0/g,"").length===5);
const spaces=new Map(),counts={},patterns={},sent=[];
for(let a=1;a<L;a++)for(let b=a+1;b<L;b++){if(b===(a^b))throw Error();for(let c=b+1;c<L;c++){
 if(c===(a^b))continue;
 const V=[a,b,c,a^b,a^c,b^c,a^b^c].sort((x,y)=>x-y),key=V.join(",");
 if(spaces.has(key))continue;
 let bad=[];for(let [i,j,k] of T){
   const [A,B,C]=[Q[a],Q[b],Q[c]];
   if(!(mul(A[i],mul(B[j],C[k])^mul(B[k],C[j]))^mul(B[i],mul(A[j],C[k])^mul(A[k],C[j]))^mul(C[i],mul(A[j],B[k])^mul(A[k],B[j]))))bad.push((1<<i)|(1<<j)|(1<<k));
 }
 spaces.set(key,bad);const tag=bad.length+":"+bank.some(s=>bad.every(b=>(s&b)!==b));counts[tag]=(counts[tag]??0)+1;
 if(bad.length){let u=bad.join(",");patterns[u]=(patterns[u]??0)+1;if(!sent.some(z=>z[0]===u))sent.push([u,V]);}
}}
return {spaces:spaces.size,counts,patterns,sent};
})());
```
