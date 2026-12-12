# Frobenius carry across the Paley tournament family

This extends the [five-vertex synchronized carry obstruction](https://github.com/eliottcassidy2000/math/blob/829c8c7982aa94dcf15d7f5025a51f7ee314356a/research/chan_pak_five_vertex_frobenius_lift_obstruction.md) to an orbit-count criterion and a higher-precision obstruction with symmetry. The archive's [ordered-join orientation current](https://github.com/eliottcassidy2000/math/blob/21b7aae1e930171145308f6d5acd7f2b987bc9a7/01-canon/theorems/THM-3369-skew-deletion-response-and-ordered-join-orientation-current.md) is a reminder that symmetry-resolved interfaces can retain information lost by a scalar. Here the arc orbit makes a scalar count sufficient for a *failure* test, with exact hypotheses.

Write P for the squarefree arc-weighted directed Hamilton path polynomial of an n-vertex tournament. Each path contributes a distinct monomial: its directed arcs determine its ordered path. Set H=P(1) and D_e=∂_eP(1). Let A_r=(Z/p^r)[X_e^{±1}]/(P). A lift means an endomorphism over the coefficient ring reducing to absolute Frobenius on A_1.

## Two carry criteria

**First-order, no equivariance needed.** If v_p(H)=1 and p divides every D_e, no lift exists on A_2. In fact represent the images of the variables by Y_e=X_e^p+pG_e. Preservation of the relation gives P(Y)=KP mod p². Reduction mod p and cancellation of the nonzero polynomial P in the Laurent domain give K=P^(p−1) mod p. At the all-ones tuple K(1)=0 mod p, while P(Y(1))=H mod p² by the derivative condition. This contradicts v_p(H)=1. The tuple is a point of the special fiber only, and the identity is evaluated in the ambient Laurent ring.

**Higher precision, with equivariance.** Suppose a group of automorphisms of the tournament acts transitively on arcs. Put v=v_p(H)≥1 and assume again p divides every D_e. Then there is no lift on A_(v+1) commuting with this arc action. For such a lift, images of any two arcs carried to one another agree in the quotient after permutation of coordinates. Evaluating all coordinates at 1 makes their scalar representatives congruent modulo H, hence modulo p^v. Let u be the representative value for one arc; all representatives are u mod p^v, and u=1 mod p. In P(Y(1)) replace every value by u. Linear Taylor corrections vanish mod p^(v+1) because the derivatives at the all-u tuple reduce to the D_e, and higher corrections vanish because 2v≥v+1. Homogeneity therefore gives P(Y(1))=P(u,…,u)=u^(n−1)H, nonzero modulo p^(v+1). The right side K(1)H is zero at that precision, by the same mod-p cancellation. This argument does not average algebra homomorphisms, and does not rule out nonsymmetric higher-precision maps.

## Exact Paley instances

Take the arc x→y when y−x is a nonzero square in F_q for prime q≡3 mod 4. Translation and multiplication by a square are transitive on arcs. Double-count occurrences of an arc in a path: every derivative D_e is 2H/q, since every path uses q−1 arcs and there are q(q−1)/2 arcs. Thus for any p≠q with v_p(H)=1 the first test applies. At p=q one must actually test the derivative, not apply divisibility of H alone.

- q=3: H=3. At p=3, D_e=2, so the all-ones obstruction does not apply.
- q=7: H=189=3³·7 and D_e=54. The first-order all-ones carry vanishes at 3, but there is no arc-equivariant lift modulo 81. The first-order test does not apply at 7.
- q=11: H=95,095=5·7·11·13·19. No lift mod p² at p=5,7,13,19.
- q=19: H=1,172,695,746,915=3²·5·7·11·19·23·774463. No lift mod p² at p=5,7,11,23,774463. At 3 there is no arc-equivariant lift mod 27. The factors above were checked by exact trial division.

For q=7 the special fiber at p=3 has only the all-positive and all-negative singular points in the torus. Indeed the torus points are the sign patterns, and at a sign pattern s the derivative vanishes iff the value difference obtained by flipping the edge is zero mod 3 (the difference is 2s_e∂_eP). The exhaustive sign transform below finds just two singular points, both with P(s)=189, so neither gives a mod-9 carry obstruction. This checks rational points over F_3, not over its algebraic closure or the full Jacobian ideal.

The map used here goes from marked path polynomials to their Frobenius discrepancy at a fixed point. It loses the rest of the Jacobian data, does not construct a paired chart or an absolute shtuka, and needs no Schanuel assumption. To advance beyond it one can check the carry against the full Jacobian ideal over extension fields or classify nonsymmetric higher-precision lifts.

## Exact replay

```js
function paley(q){const sq=new Set(Array.from({length:(q-1)/2},(_,i)=>(i+1)**2%q));const out=Array.from({length:q},(_,a)=>Array.from({length:q},(_,b)=>b).filter(b=>sq.has((b-a+q)%q)));let H=0n;
// Translation invariance: fix initial vertex 0.
const dp=Array(1<<(q-1));dp[0]=Array(q).fill(0n);dp[0][0]=1n;
for(let m=0;m<dp.length;m++){const a=dp[m];if(!a)continue;for(let i=0;i<q;i++)if(a[i])for(const j of out[i])if(j>0&&!(m>>(j-1)&1)){const k=m|1<<(j-1);if(!dp[k])dp[k]=Array(q).fill(0n);dp[k][j]+=a[i];}}
return BigInt(q)*dp[dp.length-1].reduce((v,x)=>v+x,0n);
}
function sign7(){
const q=7, e=[], E=Array.from({length:q},()=>Array(q).fill(-1));
for(let i=0;i<q;i++)for(let j=0;j<q;j++)if([1,2,4].includes((j-i+q)%q)){E[i][j]=e.length;e.push([i,j]);}
const a=new Int16Array(1<<e.length);let hp=0;
function paths(i,vis,m){if(vis===127){a[m]++;hp++;return;}
for(let j=0;j<q;j++)if(!(vis>>j&1)&&E[i][j]>=0)paths(j,vis|1<<j,m|1<<E[i][j]);}
for(let i=0;i<q;i++)paths(i,1<<i,0);
for(let z=1;z<a.length;z*=2)for(let b=0;b<a.length;b+=2*z)for(let j=b;j<b+z;j++){const u=a[j],v=a[j+z];a[j]=u+v;a[j+z]=u-v;}
let sing=0,obs=0,first=null;const hist={};
for(let m=0;m<a.length;m++)if(a[m]%3===0){let ok=true;for(let i=0;i<e.length;i++)if(a[m^(1<<i)]%3!==0){ok=false;break;}if(ok){sing++;hist[a[m]]=(hist[a[m]]??0)+1;if(a[m]%9!==0){obs++;if(!first)first={mask:m,value:a[m],edges:e.filter((_,i)=>m>>i&1),gradient:e.map((_,i)=>(a[m]-a[m^(1<<i)])*(m>>i&1?-1:1)/2)};}}}
return {hp,sing,obs,hist,first};}
const expected=[3n,189n,95095n,1172695746915n];
for (const [i,q] of [3,7,11,19].entries()) if(paley(q)!==expected[i])throw Error("path census");
const s=sign7();
if(s.hp!==189||s.sing!==2||s.obs!==0||s.hist[189]!==2)throw Error("sign census");
for (let d=2; d*d<=774463; d++) if(774463%d===0)throw Error("factor");
```
