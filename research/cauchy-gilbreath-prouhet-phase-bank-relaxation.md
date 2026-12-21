# Free starting phases reduce the drift, but it stays exponential

For the six-cell Prouhet collar at dilation 3, allow the two tapes to choose different starting phases, keeping one integer drift M>=3. The [common-phase cutoff](https://github.com/eliottcassidy2000/math/blob/568c80c7a1b424faed2712ecf94b6061c2b8dced/research/cauchy-gilbreath-prouhet-collar-six-prime-classes.md) no longer applies to their union. There is nevertheless an exponential drift cost even for a single tape and **any** choice of A or B at each block: use only the six sites that A,G and B,G have in common.

## Shared-site lower bound

The fixed sites within each block are i in {0,1,5,6,7,8}, with levels (0,2,4,2,2,0), plus the two common collar sites. In the circular interval computation they are the six starts `ci+t a_i`, and the extended starts are again 0 and c+2t. The exact maximum uncovered-gap threshold H_fixed is as follows. In particular if m>=H_fixed(p), no nonzero drift mod p can prevent these *shared sites alone* from exhausting the residue classes.

| p mod 9 | 1 | 2 | 4 | 5 | 7 | 8 |
|---|---:|---:|---:|---:|---:|---:|
| H_fixed(p) | (5p−5)/9 | (4p+1)/9 | (6p−6)/9 | (6p−12)/9 | (4p−1)/9 | (5p−4)/9 |

Use the very same affine-breakpoint proof as for the common-phase union; deleting starts can only remove comparisons and does not change the bounds on intercepts and denominators. The complete finite certificate below checks 166 small moduli and 43,776 stable affine gap lines. Applying the prime number theorem for fixed progressions to the three pairs of classes gives the universal lower bound `exp((37/20+o(1))*m)` on a locally admissible drift, since (9/5+9/4+3/2)/3=37/20. This does not claim the exponent is optimal for either complete tape.

## Exact price of allowing two phases, first four rungs

For the actual complementary Prouhet words, test nonzero M mod each odd prime, allowing separate avoids for the two sets. The mod-3 test is handled by dilation, and primes larger than the tape length 9m+2 cannot obstruct either set individually. The unavoidable product first differs from the shared-phase case at eight blocks, where 19 and 29 are no longer individually mandatory and the least locally admissible drift drops by a factor exceeding 1,000.

| Blocks | Odd mandatory primes >=5, separate phase | Least drift, separate | Least drift, common |
|--:|--|--:|--:|
| 1 | none | 6 | 6 |
| 2 | 5,7 | 35 | 35 |
| 4 | 5,7,11 | 1,925 | 11,935 |
| 8 | 5,7,11,13,17 | 15,655,640 | 16,830,578,765 |

Neither table asserts prime realization. For the exact separate minima, the replay tests successive multiples of just the individually mandatory factors.

```js
console.log((()=>{
 const A=[0,2,2,4,3,4,2,2,0], B=[0,2,3,2,4,4,2,2,0];
 const labels=[];for(let i=0;i<9;i++){if(A[i]===B[i]) labels.push([i,A[i]]);}
 const value=p=>{switch(p%9){case 1:return(5*p-5)/9;case 2:return(4*p+1)/9;case 4:return(6*p-6)/9;case 5:return(6*p-12)/9;case 7:return(4*p-1)/9;case 8:return(5*p-4)/9;}};
 const gaps=(p)=>{
 let iv=1;while(9*iv%p!==1)iv++;
 const mod=x=>(x%p+p)%p,F=labels.map(([i,h])=>[mod(i*iv),h]),rows=new Map();
 function add(key,t){if(t<1||t>=p)return;let U=[...new Set(F.map(([a,b])=>mod(a+b*t)))].sort((a,b)=>a-b),E=mod(iv+2*t);rows.set(key,U.map((u,k)=>mod(U[(k+1)%U.length]-u)-Number(u===0||u===E)));}
 add("lo",1);add("hi",p-1);
 for(let i=0;i<F.length;i++)for(let j=0;j<F.length;j++){let [a,b]=F[i],[c,d]=F[j];if(b===d)continue;for(let k=-5;k<=5;k++)for(let h=-1;h<=2;h++)add([i,j,k,h].join(),Math.floor((c-a+k*p)/(b-d))+h);}
 return rows;
 };
 let small=0,large=0;
 for(let p=5;p<500;p+=2)if(p%3){const v=Math.max(...[...gaps(p).values()].flat());if(v!==value(p))throw Error(["small",p,v,value(p)]);small++;}
 for(let r=1;r<108;r+=2)if(r%3){
 let p=r;while(p<500)p+=108;
 const F=gaps(p), G=gaps(p+108);if(F.size!==G.size)throw Error("stable domain");let tight=false;
 for(const [k,arr] of F){const v=G.get(k);if(!v||v.length!==arr.length)throw Error("stable sorting");for(let i=0;i<arr.length;i++){
 let a=arr[i]-value(p),b=v[i]-value(p+108);
 if(a>0||b>a)throw Error(["affine violation",r,k,a,b]);
 if(!a&&!b)tight=true;large++;
 }}
 if(!tight)throw Error(["no stable tight candidate",r]);
 }
 return {small,large};
})());
const A=[0,2,2,4,3,4,2,2,0],B=[0,2,3,2,4,4,2,2,0];
function prime(p){if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;}
function check(n,p,M){
 const S=[new Set(),new Set()];
 for(let j=0;j<n;j++){
   let u=0;for(let b=j;b;b&=b-1)u^=1;
   for(let i=0;i<9;i++){
      S[u].add((M*(9*j+i)+A[i])%p);
      S[1-u].add((M*(9*j+i)+B[i])%p);
   }
 }
 for(const x of S){x.add(M*9*n%p);x.add((M*(9*n+1)+2)%p);}
 return S.every(x=>x.size<p);
}
function census(r){
 const n=2**r,P=Array.from({length:9*n-2},(_,i)=>5+i).filter(prime);
 const F=P.filter(p=>!Array.from({length:p-1},(_,i)=>i+1).some(M=>check(n,p,M)));
 const D=F.reduce((x,p)=>x*p,1);
 let a=1;while(a*D<3||P.some(p=>!check(n,p,a*D%p)))a++;
 return [F,a*D];
}
console.log([0,1,2,3].map(census));
```
