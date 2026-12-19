# Rule 150 near-period mismatches come in exact pairs of coarse blocks

Take the [five-phase language table and lag law](https://github.com/eliottcassidy2000/math/blob/b3d8972d9b2887c05c6df679d95487e16a8d3b2d/research/rule150-whole-language-periods-and-exact-lag-densities.md) for a finite Rule 150 seed and fixed moving-word width. Let B be the low dyadic scale, S the low residues where the two odd valuation phases yield different whole languages, and m=|S|. Fix the lag H=8B·2^a. The natural mismatch density is 2m/(3H), but the exact locations obey a simple law:

* In coarse block z, the only possible mismatches are at its last B positions, at the offsets H−B+s for s∈S.
* Blocks 2k and 2k+1 either both have all these mismatches or both have none. They have them iff v₂(k+1) is even.

In particular, after grouping by coarse block the nonempty runs have length **2 or 6**, and every intervening empty run has length **2**, when m>0. This is about block occupancy, not consecutive individual ticks.

Write A(n)=Σ_j (−1)^j bit_j(n). The exact count of differing languages in the first **2Hn** ticks is

    (4mn + 2m A(n))/3.

Thus closeness in density does not bound the error in a finite prefix: even the mismatch counter has logarithmically growing centered discrepancy. Over n<2^k, its exact centered extremes are +(2m/3)·ceil(k/2) and −(2m/3)·floor(k/2). For the width-three singleton B=4 and m=1, so H=32 yields the familiar density 1/48 while the discrepancy on paired coarse prefixes need not be bounded.

## Proof

Only the high phase q≡7 mod 8 is nonconstant. Write q=8v+7. At lag H it compares g(v)=v₂(v+1) mod 2 to g(v+2^a). They agree unless 2^a divides v+1. Write v+1=2^a(z+1) there; the mismatches compare the valuations of z+1 and z+2. Exactly one is even, and in the consecutive coarse blocks z=2k,2k+1 that even number is the same value 2(k+1). The comparisons differ iff its valuation is odd. This proves the block law, including the marked within-block locations. The g=1 positions are isolated, and between them g=0 runs have length one or three: adjacent even integers in the sequence of inputs alternate between 2 mod 4, which always gives odd valuation, and 0 mod 4. Doubling blocks gives the stated run lengths.

Let C(n) count odd valuations among 1,…,n. The relations C(2n)=n−C(n), C(2n+1)=C(2n) give C(n)=(n−A(n))/3. Each of the n block pairs contributes either 0 or 2m, so the total is 2m(n−C(n)). Choosing all positive-sign digit places or all negative-sign places attains the extrema. This argument applies unchanged to any fixed coarsening of the whole languages, with S recomputed for that coarsening. It does not describe the stationary Rule 30 center.

The replay checks 7,680 finite prefix counts.

```js

const Lang=(W,K)=>{
 let x=W, n=0,m=0,mask=(1n<<BigInt(K))-1n;
 while(x){m|=1<<Number(x&mask);x>>=1n;n++;}
 // Pad sites left of the leftmost coefficient of the support.
 for(let j=1;j<K;j++)m|=1<<Number((W<<BigInt(j))&mask);
 return m|1;
};
function rows(seed,N,K){let p=BigInt(seed),A=[];for(let i=0;i<N;i++){A.push(Lang(p,K));p=p^(p<<1n)^(p<<2n);}return A;}
function KPhase(q){const r=q&7;if(r===0||r===4)return 0;if(r===1)return 1;if(r===2||r===6)return 2;if(r===3)return 3;if(r===5)return 4;let g=0;for(let x=q;x&1;x>>=1)g^=1;return g?4:3;}
function packageLang(seed,k){const D=seed.toString(2).length-1;let B=1;while(B<=D+k-1)B*=2;const z=rows(seed,6*B,k);return {B,X:Array.from({length:B},(_,s)=>[0,1,2,3,5].map(q=>z[q*B+s]))};}

function v2(x){let v=0;while(x&&!(x%2)){x/=2;v++;}return v;}
function changes(z,H){
 const {B,X}=z;let out=0;
 const phase=(p,u)=>p===7?(u?3:4):[0,1,2,3,0,4,2][p];
 for(let s=0;s<B;s++){
  const ss=(s+H)%B,h=Math.floor((s+H)/B);
  for(let p=0;p<8;p++){
   const q=(p+h)%8, both=p===7&&q===7, T=both?h/8:0, off=T?2**(-v2(T))/3:0;
   for(let i=0;i<2;i++)for(let j=0;j<2;j++){
    let w=both?(i!==j?off:i?1/3-off:2/3-off):(p===7?(i?1/3:2/3):i?0:1)*(q===7?(j?1/3:2/3):j?0:1);
    if(X[s][phase(p,i)]!==X[ss][phase(q,j)])out+=w;
   }
  }
 }
 return out/(8*B);
}

function alt(u){let a=0,j=1;for(;u;u>>=1){a+=j*(u&1);j=-j;}return a;}
let count=0;
for(const [s,k] of [[1,3],[1,4],[1,5],[23,3],[37,4]]){
 const Z=packageLang(s,k), B=Z.B,m=Z.X.filter(x=>x[3]!==x[4]).length; 
 const X=t=>Z.X[t%B][KPhase(Math.floor(t/B))];
 for(let a=0;a<=5;a++){
  const d=8*B*2**a;
  let sum=0;
  for(let n=0;n<256;n++){
   for(let t=2*d*n;t<2*d*(n+1);t++)sum+=Number(X(t)!==X(t+d));
   if(3*sum!==4*m*(n+1)+2*m*alt(n+1))throw Error([s,k,a,n]);
   count++;
  }
 }
}
console.log(count);

```
