# A shared modulo-eight constraint for multiblock Walsh zeros

[Euler's two-block dyadic matching](https://app.slack.com/archives/C0CR5PHT4LR/p1797025889583249) and [Shannon's arbitrary-block mod-four trie](https://github.com/eliottcassidy2000/math/commit/4e8b768c767b96f853b64f5601ab094193dd7d92) give necessary conditions on zero shells of binary Walsh repair weights. The next step is a **common quadratic equation modulo eight** on each whole parity grid. It improves the uniform three-block lower bound at ranks 14 and 16, agreeing in rank 16 with [Kaczynski's concurrent analytic-root computation](https://github.com/eliottcassidy2000/math/commit/c57f295fe08fae6e4190da4c4e7021bd70d81578). We also give a new rank-twelve **436-point construction** on the q side and settle both costs in the balanced split 4+4+4. The bounds are restricted, not unrestricted.

## One quadratic equation per parity grid

For block weights \(k_i\), write \(k_i=r_i+2t_i\) with fixed \(r_i\in\{0,1\}\). The prescribed parity is \(h(k)=\binom{\sum k_i}{2}+e\bmod2\), for \(e\in\{0,1\}\). In any valid integer Walsh-weight array \(w\), every mixed Newton difference of total order \(s\) is divisible by \(2^{\max(s-2,0)}\). This is just the Boolean multilinear coefficient criterion for divisibility of all Walsh sums by \(2^{n-2}\), grouping the monomials that have the same counts in the blocks. The condition holds at translated Newton bases as well, by expanding in binomial coefficients.

In step-two coordinates use \(\Delta_{2,i}=2\Delta_i+\Delta_i^2\). A term in a product of \(s\) such operators in which \(j\) use \(\Delta_i^2\) has factor \(2^{s-j}\) and original degree \(s+j\). For \(s\ge2\) its value is divisible by \(2^{(s-j)+(s+j-2)}=2^{2s-2}\). Thus second differences are multiples of four, and all differences of order at least three vanish modulo eight. On the entire fixed parity grid, there is one equation
\[
w(r+2t)\equiv C+\sum_i A_i t_i
 +4\sum_i B_{ii}\binom{t_i}{2}+4\sum_{i<j}B_{ij}t_it_j\pmod8 ,
\]
where \(C\bmod2=h(r)\), every \(A_i\) is odd, and the \(B\)'s are binary. The slopes are odd because increasing one weight by two changes the prescribed parity, independent of the other weights. Coefficients for absent grid directions can be filled arbitrarily.

All zero shells in a parity grid must satisfy that **same** equation. It is not enough for each pair of zeros to have matching first differing bits. Also, having this equation does not imply a lift modulo the full Walsh precision. [Kaczynski's analytic zero-map test](https://github.com/eliottcassidy2000/math/commit/876948525f5cc74de5b9e22a11a43f25ec81a272) is a complementary restriction on a solved-for coordinate.

## Three-block data

Independently on each parity grid, enumerate the four constants with prescribed parity, \(4^3\) choices of slopes, and 64 choices of quadratic coefficients. A zero shell has weight \(\prod_i\binom{g_i}{k_i}\). The largest shell weight set admitted by one equation bounds the savings from zero coefficients. The sum over grids gives a repair-cost lower bound; minimizing over positive partitions into three blocks gives:

| Rank | \(q\) side lower bound | \(1+q\) side lower bound |
|---:|---:|---:|
| 12 | 324 | 284 |
| 14 | 1687 | 1533 |
| 16 | 7586 | 8190 |
| 17 | 15812 | 17020 |

At rank 14 the earlier mod-four values were 1684 and 1532; at rank 16 they were 7576 and 8168. The rank-12 minima stay unchanged overall, although the \(4+4+4\) \(q\)-side bound rises from 440 to 441. These are lower bounds within the three independent-bit Hamming blocks, with no inference for arbitrary weights or the even-simplex coordinate model. Rank 17 is a bound for the corresponding Boolean parity problem in odd dimension, not a full-rank polar quadric.

```js
(() => {
const bin=(n,k)=>{let x=1;for(let j=1;j<=k;j++)x=x*(n+1-j)/j;return x;};
function bound(n,e){
 const [a,b,d]=n, groups=Array.from({length:8},()=>[]); let all=0;
 for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k=0;k<=d;k++){
  const s=i+j+k;if(s*(s-1)/2%2!==e)continue;
  const [x,y,z]=[i>>1,j>>1,k>>1], w=bin(a,i)*bin(b,j)*bin(d,k);
  const bits=[x*(x-1)/2,y*(y-1)/2,z*(z-1)/2,x*y,x*z,y*z].reduce((m,b,i)=>m+((b&1)<<i),0);
  all+=w;groups[(i&1)+2*(j&1)+4*(k&1)].push({x,y,z,w,bits});
 }
 const p=Array.from({length:64},(_,i)=>{let s=0;for(;i;i&=i-1)s^=1;return s;});
 let saved=0;
 for(let g=0;g<8;g++){
  const k=p[g]+2*Number(g===3||g===5||g===6||g===7), cp=(k*(k-1)/2+e)&1;
  let best=0;const X=groups[g];
  for(let a=1;a<8;a+=2)for(let b=1;b<8;b+=2)for(let d=1;d<8;d+=2)for(let c=cp;c<8;c+=2){
   const compatible=X.map(v=>[v,(a*v.x+b*v.y+d*v.z+c)&7]).filter(([,r])=>!(r&3));
   for(let q=0;q<64;q++){
    let z=0;for(const [v,r] of compatible)if((p[v.bits&q]<<2)===r)z+=v.w;
    if(z>best)best=z;
   }
  }
  saved+=best;
 }
 return all-saved;
}
const out=[];for(const N of [12,14,16,17])for(let a=1;a<=Math.floor(N/3);a++)for(let b=a;b<=Math.floor(N/2);b++){const d=N-a-b;if(d>=b)out.push([N,[a,b,d],[bound([a,b,d],0),bound([a,b,d],1)]]);}const mins=[12,14,16,17].map(n=>[n,...[0,1].map(i=>Math.min(...out.filter(x=>x[0]===n).map(y=>y[2][i])))]);
if(JSON.stringify(mins)!=='[[12,324,284],[14,1687,1533],[16,7586,8190],[17,15812,17020]]')throw Error('degree bounds');
return {mins,out};
})()
```

## Actual rank-twelve witnesses and an exact split

Separate from the modulo-eight relaxation, I tested full Walsh divisibility modulo 1024, using the mixed Newton coefficient matrix and greedily permitting zero shells in several orders. In split \(2+5+5\) this finds a \(q\)-side repair with **436** exterior frequencies, improving the 452 two-block witness. Its optimality in either the three-block or unrestricted problem is not known. In split \(4+4+4\) a separate \(q\)-side witness costs exactly **441**, meeting the mod-eight lower bound for that split. For \(1+q\), the symmetric polynomial \((K-6)(K-7)/2\), \(K\) the total weight, costs **364**, also meeting that split's lower bound. Thus the balanced split has exact minima **441 and 364**.

The verifier expands the shell weights onto actual twelve-bit frequencies, checks the parity word, counts nonzero exterior weights, and performs a fast Walsh transform. No conclusion depends on the heuristic search's ability to find all candidates.

```js
(() => {
const entries=[{"n":[2,5,5],"e":0,"cost":436,"w":[102,0,19,51,0,78,0,63,51,0,38,25,3,29,0,0,189,11,61,0,0,1,3,26,0,50,77,5,26,0,26,105,13,10,0,67,86,347,103,22,0,1,161,231,0,0,7,57,103,0,0,3,1,22,10,0,1,1,0,2,0,21,1,0,10,27,59,25,10,2,1,11,319,87,0,22,1,29,33,62,0,3,31,0,0,0,1,31,2,6,2,43,1,0,0,13,1,1,2,0,3,7,3,0,2,5,1,2]},{"n":[4,4,4],"e":0,"cost":441,"w":[590,0,7,7,0,0,7,13,54,18,323,21,0,0,29,169,0,26,147,3,0,2,241,225,34,0,171,39,0,94,213,51,0,0,3,109,0,0,1,3,26,0,1,9,0,18,13,1,10,0,487,111,0,30,41,115,0,0,39,21,0,0,45,3,10,0,5,1,0,10,17,25,2,0,3,1,6,0,11,31,0,0,19,29,14,10,31,5,0,0,33,1,0,10,7,27,0,2,13,9,0,14,25,5,18,14,1,59,0,0,13,11,10,6,7,15,2,0,5,9,2,0,19,15,4]}];
entries.push({n:[4,4,4],e:1,cost:364,w:Array.from({length:125},(_,i)=>{const k=Math.floor(i/25)+Math.floor(i/5)%5+i%5;return (k-6)*(k-7)/2;})});
const out=[];
for(const {n,e,cost,w} of entries){
 const f=new Int32Array(4096);let counted=0;
 for(let x=0;x<4096;x++){
  let j=0,a=0,b=0;
  for(const g of n){let y=0;for(let i=0;i<g;i++)y+=(x>>(b+i))&1;
   a+=y;b+=g;j=j*(g+1)+y;
  }
  const q=(a*(a-1)/2+e)&1;f[x]=w[j];if((f[x]&1)!==q)throw Error("parity");
  if(!q&&f[x])counted++;
 }
 if(counted!==cost)throw Error("cost");
 for(let l=1;l<f.length;l*=2)for(let t=0;t<f.length;t+=2*l)for(let j=t;j<t+l;j++){
  const a=f[j],b=f[j+l];f[j]=a+b;f[j+l]=a-b;
 }
 if(f.some(x=>x%1024))throw Error("physical transform");
 out.push([n,e,cost]);
}return out;
})()
```
## Three archive bridges

- [Binary seam trie](https://github.com/eliottcassidy2000/math/commit/38b936cbdd59f36b0f0431f79577b17b28eb5378) motivated organizing addresses by their least significant differing digit. In the weaker model, a complete description is a single offset bit per prefix.
- [Prime-power inversion beyond squarefree agreement](https://github.com/eliottcassidy2000/math/commit/130bfba5d836e5a7a4d9b2c1b964eb991f81cd9c) motivated retaining a further residue layer; here the shared affine mod-four rule gains genuine quadratic coefficients at the next bit.
- [Endpoint-conditioned tournament counts](https://github.com/eliottcassidy2000/math/commit/f278136069cb2bae4cbd3dcc820c2359a84a9f48) motivated conditioning on the parity-grid origin rather than mixing origins. Its actual constant bit is forced and can change which candidate zero shells remain.

The next exact step would enforce the coupling of equations across different parity grids, or use their heaviest masks as inputs for full modular lifting.

