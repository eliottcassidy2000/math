# Mixed polarized depth: the exact regular-cover kernel, including ramified dyadic stages

This complements [the arbitrary-cover orbit ledger](https://github.com/eliottcassidy2000/math/commit/d8a769514ab26b80ee08e2be97405f644f6e03f0) and the primitive-mark cover. It is a local symplectic lattice model for the gluing research, not an absolute shtuka.

Let O be the integers of a finite extension of Q_p, π a uniformizer, q the residue cardinality, τ=v_π(2). Take full symplectic transport in rank 2r. A self-annihilating depth-e mark of a fixed profile lifts to the lattice with exponents a_i on e_i and e−a_i on f_i in a symplectic basis, with 0≤a₁≤⋯≤a_r≤e/2. Set d=e−2a₁, the largest gap. For r≥2 set h=e−a₁−a₂, the cross-gap to the second pair, and b=min(d−h,τ). For r=1 put b=0. The trivial gap d=0 has a one-sheet repair. If d>0, write R_d=#{u mod π^d : u²=1}.

**Exact regular repair degree under full transport:**

    |Sp_(2r)(O/π^d)| / [R_d · q^(b (binom(2r,2)−1))].

The group order is q^((d−1)r(2r+1)+r²) ∏_(i=1..r)(q^(2i)−1). When the maximum gap is attained twice, or p is odd, b=0 and the denominator is precisely the scalar kernel. A unique maximum at p=2 gives extra invisible directions: at most one digit over unramified dyadic O, but potentially τ digits over ramified O. The ordinary repair degree is still the single orbit's size; the regular cover must kill the whole permutation action, whose kernel is the intersection of conjugates of the stabilizer.

## Two tests for the kernel

Work in R=O/π^d. Let J be the standard alternating matrix. A matrix g fixes the diagonal lattice exactly when each coefficient of g has the divisibility required by the difference between its target and source exponents. Thus the action already factors through depth d.

For r≥2, fixing **every** conjugate amounts to exactly the two conditions below:

1. g is scalar modulo π^h.
2. The bilinear matrix Jg is alternating modulo π^d, equivalently ⟨gv,v⟩=0 for every v.

For necessity in test 2, take any primitive v as e₁ and apply the gap-d condition on its coefficient along f₁. To obtain test 1, take any primitive ordered orthogonal pair v,w independent mod π as e₁,e₂ and apply the cross-gap condition to the coefficient of gv along f₂. For fixed v, a symplectic extension provides such w spanning the rest of v^⊥, and test 2 handles v itself. Hence gv is proportional to v mod π^h. Applying this to the basis and pairwise sums forces g scalar mod π^h. For sufficiency, all exponent differences are at most h except the gap from the first e-direction to its own dual f-direction when the longest pair is unique. The scalar condition handles the former, and the alternating condition handles the latter in every symplectic frame. If the longest is repeated then h=d and the scalar condition already suffices. In rank two, test 2 alone forces a scalar: a 2-by-2 alternating matrix is a multiple of J.

## Why the last dyadic digits have an alternating space

We have 2h≥d. Write g=uI+π^h X. Test 2 makes JX alternating mod π^(d−h), so X is self-adjoint for the symplectic pairing to that precision. In the symplectic equation the quadratic term dies because 2h≥d. The identity that remains is

    (u²−1)I + 2uπ^h X = 0  mod π^d.

Its off-diagonal equations and differences of diagonal equations force g scalar modulo π^k, where k=max(h,d−τ)=d−b. Re-express g=vI+π^k Z. Now both 2π^k and π^(2k) vanish at depth d. Consequently the symplectic equation is exactly v²=1, and test 2 is exactly that JZ is alternating mod π^b. Conversely those conditions give members of the kernel by the two tests. There are q^(b binom(2r,2)) choices of Z for each scalar root. Each matrix has exactly q^b such presentations, since changing v by π^k times a scalar preserves the root condition and translates Z by a scalar. This proves the denominator. The group order follows by symplectic basis counting over the residue field, then by the digit-lift equation, which has r(2r+1) free tangent coordinates at every step, including residue characteristic two.

## Examples and exact replay

* On Z/4 in symplectic rank four, the mixed profile (a₁,a₂)=(0,1) has ordinary degree 30, kernel size 64 and regular degree 11,520. A scalar-only calculation would mistakenly give 368,640. That latter regular degree is instead the primitive profile's degree.
* In O=Z₂[√2], at depth e=4 with profile (0,2), d=4,h=2,τ=2. There are four scalar roots modulo π⁴: writing u=a+b√2 mod 4 forces a odd and b even. The regular kernel has 4·2^10=4096 elements, a factor 1024 beyond the scalar kernel. This explicitly separates ramification from the mere residue-field characteristic.

The replay enumerates all 737,280 symplectic frames over Z/4 and checks all thirty original mixed marks for each purported kernel element. The proof handles the higher-depth and ramified cases.

```js
const v=Array.from({length:256},(_,i)=>[i&3,(i>>2)&3,(i>>4)&3,i>>6]);
const nibbles=v.map(z=>z.reduce((s,h,i)=>s+(h&1)*(1<<i),0));
const enc=x=>x.reduce((s,h,i)=>s+((h&3)<<(2*i)),0);
const pair=(a,b)=>(a[0]*b[2]+a[1]*b[3]-a[2]*b[0]-a[3]*b[1])&3;
const tables=v.map(a=>Uint8Array.from(v,b=>pair(a,b)));
const prim=v.map((_,i)=>i).filter(i=>nibbles[i]);
const marks=new Map();
for(const x of prim){
 const H=new Uint8Array(256);
 for(const y of v)if(!(pair(v[x],y)&1))for(let k=0;k<4;k++)H[enc(v[x].map((z,i)=>k*z+2*y[i]))]=1;
 marks.set(H.join(""),H);
}
const all=[...marks.values()].map(H=>[H,[...H.keys()].filter(i=>H[i])]);
if(all.length!==30)throw Error("mixed orbit");
let G=0,K=0,scalar=0;
function preserves(cols){
 for(const [H,S] of all)for(const z of S){
  const x=v[z];let a=0;
  for(let i=0;i<4;i++)a+=((x[0]*cols[0][i]+x[1]*cols[1][i]+x[2]*cols[2][i]+x[3]*cols[3][i])&3)<<(2*i);
  if(!H[a])return false;
 }
 return true;
}
for(const a of prim)for(const b of prim)if(tables[a][b]===1){
 const P=prim.filter(i=>!tables[a][i]&&!tables[b][i]);
 for(const c of P)for(const d of P)if(tables[c][d]===1){
  G++;const cols=[v[a],v[c],v[b],v[d]];
  if(!preserves(cols))continue;
  K++;
  if(cols.every((x,j)=>x.every((z,i)=>z===(i===j?cols[0][0]:0))))scalar++;
 }
}
if(G!==737280||K!==64||scalar!==2)throw Error([G,K,scalar]);
console.log({orbit:all.length,G,K,scalar,regular:G/K});
```
