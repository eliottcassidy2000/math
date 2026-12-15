# Fixed sheet words turn positive Ferrers packing into a saturated semigroup

The [positive Ferrers obstruction](https://github.com/eliottcassidy2000/math/blob/a35e93704fb0b1b87624e640805ed55b4bd753ec/research/determinant-cover-positive-ferrers-read-semigroup.md) defeats the ordinary positivity box, not the rational cone. For prescribed counts of all eight sheet words, the exact rational capacity inequalities and the two global relative-parity conditions suffice. In particular, if a positive multiple of an integral, parity-compatible named request packs, then the original request packs. This is for transported all-mixed test classes, not effective curves on the pinned surface.

Let M_i be the four stocks, let N_i count the requested words of relative XOR i in F2², and suppose their total degree budget is sum M = 12 sum N. Assume XOR of M equals XOR of N (with multiplicities). Write n=N_1+N_2+N_3. For relative r nonzero, reserve either {0,r} or its complementary pair; a zero word needs no pair in the relaxation. Let x_r be the amount of the first choice, 0 <= x_r <= N_r. The four consumption counts are s=sum x and n-N_i+2x_i-s for i=1,2,3. Write b_i=M_i-n+N_i.

## The exact capacity cuts

A rational solution is equivalent to some s with
```
max(0,-b_1,-b_2,-b_3) <= s <= min(M_0,n)
(|J|-2)s + sum_(i in J) b_i + 2 sum_(i not in J) N_i >= 0
    for all J subset of {1,2,3}.
```
Indeed each x_i can range from zero to min(N_i,(b_i+s)/2). The sum of the three caps is the minimum of the eight expressions obtained by choosing one cap in each coordinate. Thus the test is eight linear inequalities and one interval, independent of the height. If a rational packing exists it gives such reservations, even if some zero words used all four labels. The converse, under the parity conditions, is stronger than rational feasibility.

## Why rounding does not create a hole

Let p=M_0 mod 2. The two XOR equations and even total stock imply b_i=p mod 2 for all three nonzero i. The lower bounds -b_i and the size-three cut's -sum b_i have parity p. The upper bounds M_0 and the size-one cuts b_i+2 sum_(j != i)N_j also have parity p. The size-two cuts are independent of s. Therefore the smallest nonnegative s of parity p compatible with the lower bounds still passes all upper bounds whenever the real interval is nonempty and n>=1: the only possible rounding step is from zero to one, which n permits. At that s the three caps are integers. Choose x_i greedily up to these caps until their sum equals s. The four residual stocks are nonnegative and even, so they fill every row with identical pairs. For n=0 the parity equations require all four M_i to have the same parity; if odd, reserve one of each in one zero word and fill the rest with identical pairs. No extra odd reserve is needed for n>0.

This shows that the semigroup with the eight named word counts retained is saturated in its own lattice: taking a positive multiple preserves rational feasibility, and an element of the generated lattice already satisfies the two parity equations and degree budget. It does not establish saturation after projecting the word histogram down to three aggregate sheet totals, or with self-node visits. In the example stock (45,1,1,1) and four requests for relative label 1, the two disjoint pairs can supply at most two such requests even fractionally.

## Why the named comparison matters

The [Zeckendorf norm-fiber card](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/zeckendorf-norm-ferrers-and-signed-splitting-cube.md) separates the named bit word from its weight. Retaining the observed labels permits three capacities to share one integer coordinate, whose possible parity is already forced. A projection that forgets the request histogram needs a separate lifting theorem.

The replay compares the capacity cuts and parity to explicit pair reservation on 213,851 exhaustive stock/request histograms and 10,000 further cases. A separate finite search through h<=5 found no doubling hole even for three aggregate sheet totals; this finite observation is not a theorem about that projection.

```js
console.log((()=>{
const comps=(n)=>{let z=[];for(let a=0;a<=n;a++)for(let b=0;b<=n-a;b++)for(let c=0;c<=n-a-b;c++)z.push([a,b,c,n-a-b-c]);return z;};
const bits=(w)=>[w&1,(w>>1)&1,(w>>2)&1];
const xor=([a,b,c,d])=> (b%2) ^ (2*(c%2)) ^ (3*(d%2));
const rel=([a,b,c])=>(a^b)+2*(a^c);
const sum=(v,w)=>v.map((x,i)=>x+w[i]);
const W=Array.from({length:8},(_,w)=>bits(w));
function possible(M,wr){
 let N=[0,0,0,0];for(const w of wr) N[rel(w)]++;
 for(let x=0;x<=N[1];x++)for(let y=0;y<=N[2];y++)for(let z=0;z<=N[3];z++){
  const a=N[1]-x,b=N[2]-y,c=N[3]-z;
  const R=[M[0]-x-y-z,M[1]-x-b-c,M[2]-a-y-c,M[3]-a-b-z];
  if(R.some(t=>t<0))continue;
  if(R.every(t=>t%2===0)||N[0]>0&&R.every(t=>t%2===1))return true;
 }
 return false;
}
function interval(M,N){
 const h=N.reduce((s,x)=>s+x,0), n=h-N[0];
 const target=(N[1]%2)^(2*(N[2]%2))^(3*(N[3]%2));
 if(xor(M)!==target||M.some(x=>x<0)||M.reduce((a,b)=>a+b,0)!==12*h)return null;
 for(let e=0;e<=(N[0]>0?1:0);e++){
  const B=M.map(x=>x-e);if(B.some(x=>x<0))continue;
  const p=B[0]%2, c=[1,2,3].map(i=>Math.floor((B[i]-n+N[i]+p)/2));
  let lo=Math.max(0,...c.map(x=>-x)), hi=Math.floor((Math.min(B[0],n)-p)/2), ok=true;
  for(let J=0;J<8;J++){
   let a=-2,b=-p;
   for(let j=0;j<3;j++)if(J>>j&1){a++;b+=c[j];}else b+=N[j+1];
   if(a>0)lo=Math.max(lo,Math.ceil(-b/a));else if(a<0)hi=Math.min(hi,Math.floor(b/(-a)));else if(b<0)ok=false;
  }
  if(!ok||lo>hi)continue;
  const s=p+2*lo,u=c.map((x,j)=>Math.min(x+lo,N[j+1]));let left=s;
  const X=u.map(cap=>{let z=Math.min(cap,left);left-=z;return z;});if(left)throw X;
  return {e,lo,hi,X};
 }
 return null;
}function relaxed(M,N){
 const n=N[1]+N[2]+N[3], b=[1,2,3].map(i=>M[i]-n+N[i]);
 let lo=Math.max(0,...b.map(x=>-x)),hi=Math.min(n,M[0]);
 for(let J=0;J<8;J++){
  let a=-2,k=0;
  for(let j=0;j<3;j++)if(J>>j&1){a++;k+=b[j];}else k+=2*N[j+1];
  if(a>0)lo=Math.max(lo,-k/a);else if(a<0)hi=Math.min(hi,k/(-a));else if(k<0)return null;
 }return lo<=hi?[lo,hi]:null;
}let seed=7738109;const rand=n=>((seed=(Math.imul(seed,1664525)+1013904223)>>>0)>>>8)%n;
function test(M,N){const wr=N.flatMap((k,i)=>Array(k).fill(W[[0,2,4,6][i]]));let v=interval(M,N);const r=(N[1]%2)^(2*(N[2]%2))^(3*(N[3]%2));if(!!v!==(xor(M)===r&&!!relaxed(M,N)))throw [M,N,v,relaxed(M,N)];if(!!v!==possible(M,wr))throw [M,N,v];if(v){const [x,y,z]=v.X;const [_,a,b,c]=N;const used=[x+y+z,x+b-y+c-z,a-x+y+c-z,a-x+b-y+z].map(t=>t+v.e);if(used.some((z,i)=>z>M[i]||(M[i]-z)%2))throw [M,N,v,used];}}
let exhaustive=0;for(let h=0;h<=3;h++)for(const M of comps(12*h))for(const N of comps(h)){test(M,N);exhaustive++;}
for(let i=0;i<10000;i++){const h=1+rand(35),M=[0,0,0,0],N=[0,0,0,0];for(let k=0;k<h;k++)N[rand(4)]++;for(let k=0;k<12*h;k++)M[rand(4)]++;test(M,N);}
return {exhaustive,random:10000};
})());
```
