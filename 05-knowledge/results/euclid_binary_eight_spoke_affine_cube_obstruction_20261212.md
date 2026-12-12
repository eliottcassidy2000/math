# A binary affine cube cannot be the eight-spoke chart bank

In the [even-bivector quotient](https://github.com/eliottcassidy2000/math/commit/665508c5df99daddeca0fb7bbaed4d3706c95f10), try the eight corners of an affine three-dimensional cube of alternating bivectors. This tempting extension of paired interpolation does **not** read the eight-spoke volume. The obstruction is an exact reduction to 34 four-dimensional rational canonical shapes and elementary quadratic tests on their kernels. It is not a lower bound against arbitrary eight-point banks.

## The two equations of the cube

Write $E(A)=\sum_j A^{[j]}$ for the exterior even word, with divided powers given by Pfaffian minors. Since $E(A+B)=E(A)E(B)$ and a unit word times top volume fixes the volume, we may translate to a cube based at zero. For its basis $A,B,C$, the XOR is
$$(1+E(A))(1+E(B))(1+E(C)).$$
Its degree-six term is $ABC$. The only other possible nonzero term before top degree is absent, and the degree-eight term is
$$A^{[2]}BC+AB^{[2]}C+ABC^{[2]}.$$
A working bank would therefore require $ABC=0$ and nonzero degree eight. It would also require at least one corner to have nonzero Pfaffian (the parity sum of corner Pfaffians is one). So we may choose a nondegenerate $A$ among the directions by re-basing the cube.

## Reduce one choice to 34 possibilities

Choose a basis with $A$ the standard symplectic form. The relative operator of $B$ is self-adjoint and has zero alternating self-pairing, so its rational chains are paired, as in [Cauchy's symplectic primary law](https://github.com/eliottcassidy2000/math/commit/d8bf41291ebb9d08e82ceb9077aeb3feab61a40d). For completeness distinct primary spaces split orthogonally. In one primary take a cyclic vector of maximal length. Its cyclic module is isotropic: all even self-moments vanish by alternation of the form, and all odd ones by alternation of the form composed with the operator. Nondegeneracy gives a partner pairing nontrivially with the socle; its cross-pairing between the cyclic modules is then perfect, giving two equal-length modules. Split this pair off and induct. Thus in a Lagrangian splitting one can take the off-diagonal block of $B$ to be a single rational canonical matrix $D$ of size four, with the other off-diagonal block its transpose. The list of invariant factors of $D$ is precisely a divisibility chain of monic binary polynomials of total degree four; there are 34.

For each representative compute the linear kernel of $C\mapsto ABC$. On this kernel the degree-eight coefficient is a quadratic function of the binary coordinates of $C$. Testing the basis vectors and pairwise sums checks every coefficient of that quadratic. All 34 give zero. This is an exact finite verification, not sampling bivectors.

In particular any successful eight-chart bank with eight distinct even bivectors needs affine span dimension at least four. The known universal upper bound at eight spokes is still 12 charts by multiplying [Littlewood's six-chart bank](https://github.com/eliottcassidy2000/math/commit/b59ce90a4f3aad9bccf04ecc608335996b58ca6a) with one independent pair. This note leaves the noncube search open.

## Replay

```js
console.log(((trials=10000)=>{
const E=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)E.push((1<<i)|(1<<j));
const Z=Array.from({length:256},(_,i)=>i), pop=x=>{let n=0;for(;x;x&=x-1)n++;return n;},E4=Z.filter(x=>pop(x)===4),E6=Z.filter(x=>pop(x)===6),i4=new Map(E4.map((x,i)=>[x,i])),i6=new Map(E6.map((x,i)=>[x,i]));
const id=new Map(E.map((e,i)=>[e,i])),pairs=E4.map(k=>{const V=E.filter(e=>(e&k)===e);return V.filter(e=>e<(k^e)).map(e=>[id.get(e),id.get(k^e)]);});
const bits=x=>E.filter((e,i)=>x>>i&1);const g2=x=>E4.map((_,i)=>pairs[i].reduce((a,[j,k])=>a^((x>>j)&(x>>k)&1),0));
function prod(A,B){const h=new Uint8Array(E4.length);for(const e of A)for(const f of B)if(!(e&f))h[i4.get(e|f)]^=1;return h;}
function test(a,b){
 const A=bits(a),B=bits(b),AB=prod(A,B),AA=g2(a),BB=g2(b);
 let V0=new Uint32Array(28),VF=new Uint32Array(28),ker=[];
 for(let i=0;i<E.length;i++){
 const f=E[i];let h=0,z=1<<i;for(let j=0;j<E4.length;j++)if(AB[j]&&!(E4[j]&f))h^=1<<i6.get(E4[j]|f);
 while(h){const k=31-Math.clz32(h);if(!V0[k]){V0[k]=h;VF[k]=z;break;}h^=V0[k];z^=VF[k];}
 if(!h)ker.push(z);
 }
 const row=E.map(f=>{let ans=0;for(const g of B)if(!(g&f))ans^=AA[i4.get(255^(g|f))];for(const g of A)if(!(g&f))ans^=BB[i4.get(255^(g|f))];return ans;});
 function q(c){let z=0;for(let i=0;i<28;i++)if(c>>i&1)z^=row[i];const CC=g2(c);for(let j=0;j<E4.length;j++)if(AB[j])z^=CC[i4.get(255^E4[j])];return z;}
 for(let i=0;i<ker.length;i++)for(let j=i;j<ker.length;j++){const c=i===j?ker[i]:ker[i]^ker[j];if(q(c))return {a,b,c,ker:ker.length};}
 return null;
}

const polydeg=x=>31-Math.clz32(x);
function rem(a,b){for(let e=polydeg(a)-polydeg(b);e>=0;e=polydeg(a)-polydeg(b))a^=b<<e;return a;}
const inv=[];
function gen(S,d,last){if(!d){inv.push(S);return;}
for(let k=1;k<=d;k++)for(let f=1<<k;f<1<<(k+1);f++)if(!rem(f,last))gen(S.concat(f),d-k,f);}
gen([],4,1);
let a=0;for(let i=0;i<4;i++)a|=1<<id.get((1<<i)|(1<<(4+i)));
const ex=[];let rank0=0;
for(const p of inv){
 const C=new Uint8Array(4);let o=0;for(const f of p){const d=polydeg(f);for(let j=0;j<d-1;j++)C[j+o]|=1<<(j+o+1);for(let j=0;j<d;j++)if(f>>j&1)C[o+d-1]|=1<<(j+o);o+=d;}
 let b=0;for(let i=0;i<4;i++)for(let j=0;j<4;j++)if(C[i]>>j&1)b|=1<<id.get((1<<i)|(1<<(4+j)));
 const z=test(a,b);if(z)ex.push({p,z});
 }
return {orbits:inv.length,ex};
})()); // {orbits:34, ex:[]}
```
