# Exact uniform quadratic prefix counts keep one shared parity assignment

[Lagrange's prefix rank test](https://github.com/eliottcassidy2000/math/blob/369515e4feed765057290ab26975515e6d1bf501/research/lagrange-gilbreath-facing-degree-and-prefix-rank-from-colors.md) gives every prefix weight for a fixed quadratic facing register. This note computes the **minimum over all allowed parity assignments**, without independently minimizing the dyadic blocks. The basic case permits arbitrary affine changes of linear and constant coefficients and keeps the quadratic part fixed. For the general affine quadratic family the method also works, with one extra factor exponential in the number of independent variable quadratic coefficients. This starts after the binary plateau has been certified.

Let the allowed raw parity histories be parameterized affinely by eta in F2^k. Split [0,T) into b dyadic blocks (b=popcount(T), with the obvious full-cube convention). Fix a block B of dimension d. Its quadratic form in the remaining address variables has one polar rank 2r_B, independent of eta. Fix its radical basis and a symplectic basis. The Walsh sum on that block is
```
W_B(eta) = 0                          outside an affine support S_B,
         = 2^(d-r_B) (-1)^q_B(eta)    on S_B,
```
where S_B imposes the vanishing of the linear restriction on the radical. The sign q_B is quadratic in eta: it is the constant plus the sum of products of the two affine values on each symplectic pair. Both the affine equations and this polynomial retain the original names of the raw parity parameters.

For each of the 3^b sign patterns of the block Walsh sums, test if there is **one** common eta. Impose membership in the active S_B, quadratic sign equations on those blocks, and nonmembership in each inactive S_B. Expand the inactive exclusions by inclusion-exclusion. Each term restricts to just an affine parameter space. Expand the active equations by the indicators (1+(-1)^(q_B+requested_bit))/2; each resulting term is one quadratic Walsh sum on that affine space, computed by ordinary binary elimination. Thus at most 2^b eliminations per pattern suffice; a pattern occurs iff its exact count is positive. The maximum feasible sum of signed amplitudes gives the uniform minimum prefix count (T−sum_B W_B)/2. In particular a prefix with two dyadic blocks takes at most 36 eliminations even if the allowed phase space is very large. To handle variable quadratic parts, first partition the allowed parameter space by the tuple of quadratic coefficients. Its affine image dimension rho gives 2^rho fibers, each with fixed polar matrices. This is an exact bound, not a claim of polynomial time for arbitrarily many blocks or varying coefficients.

**A real window and one explicitly relaxed raw gap.** Start at 21701 and end at 21893 using all consecutive primes. Keep the 21 half-gaps exact except the last, allowed to be 6 (actual) or 7 (relaxed). At depth 5 both completions give a binary plateau of length 16 and they differ only at its right endpoint. The two opposite registers are Q and Q+1, with Q quadratic; the differing top gap is the shared parameter. On the 12-site prefix the two dyadic block counts are (2,3) and (6,1). Independent minimization reports only 3, but the same named completion guarantees **5**, with the fifth live bit always present by zero-based address 10. The 7 completion is an integer relaxation, not claimed to be another consecutive-prime window.

This is the positional counterpart of [the quadratic rank statistic](https://github.com/eliottcassidy2000/math/blob/05273ea2bfa65cadda89cf3518081f0214d27f6f/research/lagrange-gilbreath-dyadic-plateau-quadratic-rank-screen.md) and the rank-free per-block bound discussed in the thread. The [sunflower Pascal pulse archive](https://github.com/eliottcassidy2000/math/commit/de000f35478c57a9c0798244497d5af4ba3d6a47) motivates independent address contributions but joint overlaps; the [two-cover feedback replay](https://github.com/eliottcassidy2000/math/commit/b293deecbd3e0b66e3dffdbf0707000ef9b947a1) distinguishes separately optimal reports from a common witness; the [marked Chan–Pak cut decoder](https://github.com/eliottcassidy2000/math/commit/6da6d44e93d1b866f648fcaa2317bf63a251ceb9) motivates carrying the same named columns through the local decomposition. No finite or infinite prime wall renewal follows without establishing the necessary binary regions.

Replay of the consecutive-prime anchor and the two-completion contrast:
```js
const trial=n=>{if(n<2)return false;for(let d=2;d*d<=n;d++)if(n%d===0)return false;return true;};
const p=Array.from({length:193},(_,i)=>21701+i).filter(trial);
const a=p.slice(1).map((v,i)=>(v-p[i])/2),D=x=>x.slice(1).map((v,i)=>Math.abs(v-x[i]));
function record(x){
 for(let j=0;j<5;j++)x=D(x);
 if(x.some(y=>y!==0&&y!==1))throw Error("not binary");
 const left=x.slice(),right=x.slice().reverse();
 for(let b=1;b<16;b*=2)for(let j=0;j<16;j++)if(j&b){left[j]^=left[j^b];right[j]^=right[j^b];}
 if(left.some((v,j)=>v&&(j.toString(2).match(/1/g)||[]).length<2))throw Error("not quadratic");
 const w=(a,b)=>right.slice(a,b).reduce((a,b)=>a+b,0);
 return {left,right,counts:[w(0,8),w(8,12)]};
}
const b=a.slice();b[b.length-1]++;
const A=record(a),B=record(b);
if(A.counts.join()!=="2,3"||B.counts.join()!=="6,1"||A.left.findIndex((v,i)=>v!==B.left[i])!==15)throw Error("unexpected prefix");
const w=(j,i)=>[A,B][j].right.slice(0,i+1).reduce((a,b)=>a+b,0);
const due=[0,1].map(j=>[...Array(16).keys()].find(i=>w(j,i)>=5));
console.log({p,A,B,due});
```
