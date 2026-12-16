# Quotient-log moments close the last two equal-ratio tiling cases

The [full continuation tiling scan](https://github.com/eliottcassidy2000/math/blob/2d5e26d1b075fbb97e4bd43deb17505aa7705105/research/gilbreath-full-continuations-multiplicative-tiling-exact-minimum-helly.md) left two primes below a million at which the equal-filler-and-scale prefix passes all its dyadic character tests. Both close: the exact minimum number of full arms is **48,598 at p=388,793**, and **106,963 at p=855,713**. As in the source, these are wheel-admissible synthetic patterns.

In both cases write p−1=8n. The labels 1,…,8 give one representative of each discrete-log class modulo 8 for g=3. Let e_d be the log of the tile entry in class d. The recentered nonzero prefix has two addresses in each class and contains the entire tile −6{1,…,8}. A whole-wheel multiplicative tiling containing that tile, with that tile dropped, gives the (n−1)-arm upper bound. An (n−2)-arm cover, the elementary counting lower bound, would have to be an exact disjoint cover of the complement of the 16 nonzero prefix points. The ordinary class counts alone do not rule it out.

## The first quotient-log moment

Write a tile-step log as c+8z, with 0≤c<8 and z mod n. Let a_c count the tile steps in class c and let T be the sum of their z across all classes. The tile entry for output class r has log c+8z+e_(r−c) modulo 8n. Its quotient log in that class is therefore
```
z + (c + e_(r−c) − r)/8   modulo n.
```
This integer offset includes the carry at the class boundary. Summing over a hypothetical disjoint cover yields eight linear congruences in a_0,…,a_7,T:
```
T + Σ_c a_c (c+e_(r−c)−r)/8 = n(n−1)/2 − stem_moment_r  mod n.
```
The stem moment is the sum of the quotients of the two occupied prefix logs in the named class r. The ninth congruence is Σ a_c=n−2 mod n. Most importantly, each a_c is a nonnegative integer, bounded above by n−2, so its residue modulo n determines it uniquely, and their **integer** sum must be n−2.

The system is invertible modulo each prime power in n in both instances. Its least nonnegative solutions for the eight counts are
```
388793: (43074,28468,41652,8056,36872,37516,11930,35425), sum 242993 = 5n−2;
855713: (66819,21706,103052,50335,88652,12537,55295,29458), sum 427854 = 4n−2.
```
Neither is an allowed count vector. The prefix does not just balance the eight buckets; each bucket must also balance its lifted moment under the same list of step logs. Combining this exclusion with the tile deletion gives n−1 in both cases. This leaves no undecided large prime among the equal-ratio tiling cases in the source's scan. It does not assert a uniform minimum for other filler ratios or for primes without that tiling.

## Exact replay

```js
const prefix=[-60,-58,-57,-55,-54,-52,-51,-49,-48,-42,-36,-30,-24,-18,-12,-6];
function check(p,g){
 const n=(p-1)/8,L=new Int32Array(p);let x=1;
 for(let j=0;j<p-1;j++){if(j&&x===1)throw Error('not generator');L[x]=j;x=x*g%p;}
 if(x!==1)throw Error('bad order');
 const e=[];for(let i=1;i<=8;i++){let j=L[i];if(e[j%8]!==undefined)throw Error('not transversal');e[j%8]=j;}
 const stem=Array(8).fill(0),count=Array(8).fill(0);
 for(const a of prefix){let j=L[p+a];count[j%8]++;stem[j%8]+=Math.floor(j/8);}
 if(count.some(x=>x!==2))throw Error('unequal counts');
 const A=Array.from({length:8},(_,r)=>[...Array.from({length:8},(_,c)=>(c+e[(r-c+8)%8]-r)/8),1,n*(n-1)/2-stem[r]]);
 A.push([1,1,1,1,1,1,1,1,0,n-2]);
 function inv(x,m){let a=x,b=m,v=1,w=0;while(b){const q=Math.floor(a/b);[a,b]=[b,a-q*b];[v,w]=[w,v-q*w];}return a===1?(v%m+m)%m:0;}
 let all=Array(9).fill(0),M=1,r=n;
 for(let q=2;r>1;q++){
  if(r%q)continue;
  let m=1;while(r%q===0){r/=q;m*=q;}
  const mod=x=>(x%m+m)%m,B=A.map(a=>a.map(mod));
  for(let j=0;j<9;j++){
   const i=B.findIndex((a,k)=>k>=j&&inv(a[j],m));if(i<0)throw Error('singular');
   [B[i],B[j]]=[B[j],B[i]];const v=inv(B[j][j],m);
   B[j]=B[j].map(a=>mod(a*v));
   for(let i=0;i<9;i++)if(i!==j){const f=B[i][j];B[i]=B[i].map((a,k)=>mod(a-f*B[j][k]));}
  }
  all=all.map((x,i)=>x+M*mod((B[i][9]-x)*inv(M%m,m)));M*=m;
 }
 return {p,n,counts:all.slice(0,8),sum:all.slice(0,8).reduce((a,b)=>a+b,0)};
}
const R=[check(388793,3),check(855713,3)];
if(String(R.map(r=>r.sum))!=="242993,427854"||String(R.map(r=>r.n-1))!=="48598,106963")throw Error(JSON.stringify(R));
```

The [integer carry gauge](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-difference-set-carry-gauge.md) distinguishes counts from overlaps and translates, the [residue-walk seam](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/gilbreath-forced-residue-walk-and-salem-seam.md) keeps the exact wrap, and the [private-hole rank test](https://github.com/eliottcassidy2000/math/blob/7351dded0b59e6d9ee52d66cb04edce43663c31c/research/gilbreath-private-hole-identity-minors-and-arity-bounds.md) retains the actual named columns. Here the analogous retained data are the quotient-log sums, not an assumption that moment compatibility certifies existence. Only their failure is used.
