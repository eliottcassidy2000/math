# Exact mixed Lagrangian strata at arbitrary rank and depth

The [finite-field state cover](gauss_absolute_polarized_lagrangian_state_cover_20261211.md) and the [rank-two depth rule](riemann_polarized_prime_power_loop_marks_and_exact_discriminant_read_20261211.md) leave the intermediate strata open in higher symplectic rank. Here is an exact recurrence for their sizes, including residue characteristic two. It recovers the known primitive count and the two parity minima, but also resolves every mixed profile.

Write L(r)=∏_(i=1..r)(1+p^i), and let T(r,e) count all self-annihilating submodules H in the standard symplectic module V=(Z/p^e)^(2r). At e=0 set T(r,0)=1; at e=1 set T(r,1)=L(r). Define I(r,a)=L(r) [r choose a]_p/L(r−a), the number of isotropic a-planes over F_p. Indeed, count pairs of an a-plane and a Lagrangian containing it, using the symplectic quotient at the a-plane; the formula for L(r) itself follows inductively by counting a line in a Lagrangian.

For e≥2, letting a=dim(H mod p), the contribution of that stratum is exactly
```
I(r,a) · p^((e−2)a(r−a) + (e−1)a(a+1)/2) · T(r−a,e−2).
```
Sum over 0≤a≤r. Keeping the summands instead of totaling them gives sizes of all the nested profiles.

## Double count of the primitive part

Fix the image U of H mod p. It must be isotropic. Choose a free isotropic direct summand W of rank a lifting U and contained in H. Such a W exists: lift a basis of U to H; the lifts are isotropic by containment and form a direct summand because their reductions are independent.

The number of free isotropic W lifting U is p^((e−1)d_a), with d_a=a(2r−a)−a(a−1)/2. In one new digit, lift an ordered basis in p^(2ra) ways. The pairing constraints impose exactly a(a−1)/2 independent linear equations, since adding components along the dual vectors changes each off-diagonal pairing independently. Diagonal equations vanish identically for an alternating form, including at 2. Divide by p^(a²) changes of ordered basis fixing the previous digit.

For fixed W, split it off by a symplectic basis. Then H/W is a self-annihilating subgroup in Q=W^perp/W of rank 2(r−a) at level e, contained in pQ because its reduction was exhausted by W. Self-annihilation also forces p^(e−1)Q ⊂ H/W. The quotient pQ/p^(e−1)Q becomes a standard symplectic module at level e−2 after dividing the vectors by p and the form by p², so the remaining choices are counted by T(r−a,e−2).

For fixed H, |H|=p^(er), and each of the a basis vectors of U has p^(er−a) lifts inside H. Each W is counted p^((e−1)a²) times by their ordered choices of lifts. Divide to get p^(ea(r−a)) possible W inside H. Cancelling this factor from the pair count gives the stated recurrence.

## Cover interpretation

Under full symplectic transport every complete nested profile is a single orbit. First carry W to the first a vectors of a symplectic frame (an isotropic primitive basis extends by choosing dual vectors and then splitting hyperbolic planes); then the group on Q is induced by the remaining hyperbolic block. Its reduction onto level e−2 is surjective by lifting a symplectic frame, so induction gives transitivity. The profile does not depend on W: splitting off W strips a free cyclic factors from H; quotienting H/W by p^(e−1)Q then removes exactly its p-torsion, decreasing each remaining cyclic length by one. Thus the deeper profile is intrinsic.

For example r=2, p=2, e=2 yields orbit sizes 1, 30 and 120, according to a=0,1,2, not merely the balanced and primitive sizes. At e=3 the sizes are 15, 360 and 960. The least odd-level orbit is L(r): inductively every stratum has smallest orbit at least I(r,a)L(r−a)≥L(r), with equality by always taking a=0 until e=1. The even-level minimum is the central singleton. Thus the parity rule and the primitive count are the two extremal reads of a larger orbit ledger; different marks can choose any intermediate profile. This is a finite model, not a claim about archimedean transport or an absolute shtuka.

## Exact replay

Enumerate all isotropic subgroups by adjoining orthogonal generators, independently of the recurrence. A subgroup of size p^(er) is self-annihilating. The replay checks nine cases and outputs the rank-two depth-three prediction.

```js
console.log((function(){
function census(p,r,e){
 const q=p**e,D=2*r,N=q**D,target=q**r;
 const pow=Array.from({length:D},(_,i)=>q**i);
 const coords=Array.from({length:N},(_,x)=>pow.map(z=>Math.floor(x/z)%q));
 const add=(x,y)=>coords[x].reduce((a,z,i)=>a+pow[i]*((z+coords[y][i])%q),0);
 const orth=(x,y)=>{
  let t=0;for(let i=0;i<r;i++)t+=coords[x][i]*coords[y][i+r]-coords[x][i+r]*coords[y][i];
  return t%q===0;
 };
 const seen=new Set(["0"]), pool=[[[0],[]]], out=Array(r+1).fill(0);
 for(const [H,gen] of pool){
  if(H.length===target){
    const n=new Set(H.map(x=>coords[x].reduce((a,z,i)=>a+(z%p)*p**i,0))).size;
    out[Math.round(Math.log(n)/Math.log(p))]++;continue;
  }
  const S=new Set(H);
  for(let x=1;x<N;x++)if(!S.has(x)&&gen.every(y=>orth(x,y))){
    let t=x;const K=H.slice();
    while(!S.has(t)){for(const y of H)K.push(add(y,t));t=add(t,x);}
    if(K.length>target)continue;
    K.sort((a,b)=>a-b);const key=K.join(",");
    if(!seen.has(key)){seen.add(key);pool.push([K,[...gen,x]]);}
  }
 }
 return out;
}
const L=(p,r)=>Array.from({length:r},(_,i)=>1+p**(i+1)).reduce((a,b)=>a*b,1);
const choose=(p,r,a)=>{
 let n=1,d=1;for(let i=0;i<a;i++){n*=p**(r-i)-1;d*=p**(a-i)-1;}return n/d;
};
function rule(p,r,e){
 if(e===0)return [1];if(e===1)return Array(r).fill(0).concat(L(p,r));
 return Array.from({length:r+1},(_,a)=>L(p,r)/L(p,r-a)*choose(p,r,a)
   *p**((e-2)*a*(r-a)+(e-1)*a*(a+1)/2)
   *rule(p,r-a,e-2).reduce((x,y)=>x+y,0));
}
const tests=[];
for(const [p,r,e] of [[2,1,1],[2,1,2],[2,1,3],[2,1,4],[3,1,2],[3,1,3],[2,2,2],[3,2,1],[2,3,1]]){
 const got=census(p,r,e),pred=rule(p,r,e);
 if(JSON.stringify(got)!==JSON.stringify(pred))throw Error(JSON.stringify({p,r,e,got,pred}));
 tests.push([p,r,e,got]);
}
return {tests,rankTwoDepthThree:rule(2,2,3)};
})());
```
