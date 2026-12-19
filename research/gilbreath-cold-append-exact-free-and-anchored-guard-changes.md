# Cold appends can preserve, add, or reprice composite guards

In a positive half-gap word let the first hot depth be the first depth **after row zero** at which the left height is greater than one. An append preserves all old left heights, because it cannot affect their dependency cones. But the new apex can be cold. These two facts are independent of the prime-guard cost.

A *free* guard wheel is a single even residue modulus and one residue of the start, covering every odd omitted offset by a guard prime while hitting none of the required offsets. An *anchored* wheel must also contain the given actual prime block. In the anchored case all selected guard primes divide at least one actual omitted value.

## Exact examples on consecutive primes

| Start | Old half-gap word | First positive hot depth | Appended half-gap / new apex | Minimum free modulus before → after | Minimum anchored modulus before → after |
|---:|---|---:|---|---|---|
| 3,668,857 | 6,5,4,3,2,6 | 5 | 1 / 1 | 570,570 → 9,699,690 | 616,786,170 → 616,786,170 |
| 4,937 | 3,4,3,5,1,2,7,3 | 7 | 3 / 0 | 510,510 → 9,699,690 | 510,510 → 9,699,690 |
| 141,619 | 2,3,4,6,2,7,2,3 | 7 | 1 / 1 | 9,699,690 → 9,699,690 | 822,311,490 → 822,311,490 |
| 141,613 | 3,2,3,4,6,2,7,2,3 | 8 | 1 / 1 | 9,699,690 → 9,699,690 | 822,311,490 → 822,311,490 |

The last two rows share their entire interior, their former final prime and their appended prime. They have neighboring first hot depths, not just coincident hot apices. At 4,937 the new odd interlopers are 4,995 and 4,997. The former is already covered by 3 and 5; the latter factors as 19·263, neither of which is in the original optimum. The new minimum therefore needs a new guard and pays exactly the smaller factor 19. At 3,668,857 no odd interloper is added; the *free* cost still grows by 17. The anchored wheel through the actual block does not change.

## Why the two notions differ

For an actual block, appending an ordinary gap 2 leaves the anchored minimum unchanged: the omitted values are exactly the same, and every guard prime divides a smaller composite, hence cannot divide the new prime. A free optimum, on the other hand, can place the new required offset in a previously legal forbidden residue. For an arbitrary append the set of allowable free wheels only shrinks. In the anchored case any previous minimum survives precisely when its prime set also covers all new interlopers. A larger product is not in general a proof that an earlier optimal residue is still compatible.

The [full-prime guard minimization](gilbreath-depth-nine-exact-common-guard-wheel.md) can be reused for every row of the table. For each prime at most half the last offset, record all allowed nonempty coverage masks; dynamic programming keeps the smallest product for each union. Larger odd primes can cover any single chosen omission, and cannot cover two because the offsets are even. Complete a partial mask using the least such primes, so the minimum is over all primes, not a test cutoff. An already certified anchored modulus gives a safe upper bound for this minimization. Exact anchored prices are a weighted set cover of the actual omitted values by their prime factors.

## Exact replay

```js
function free(w,U){
 function prime(p){if(p<2)return false;for(let j=2;j*j<=p;j++)if(p%j===0)return false;return true}
 const O=[0];for(const d of w)O.push(O.at(-1)+2*d);
 const J=[];for(let j=2;j<O.at(-1);j+=2)if(!O.includes(j))J.push(j);
 const all=(1n<<BigInt(J.length))-1n;
 let D=new Map([[0n,[2n,[[2,1]]]]]);let P=[];
 for(let p=3;p<=O.at(-1)/2;p+=2)if(prime(p)){const Q=new Map(D),opts=[];
  for(let a=0;a<p;a++){if(O.some(o=>(o+a)%p===0))continue;let b=0n;for(let j=0;j<J.length;j++)if((J[j]+a)%p===0)b|=1n<<BigInt(j);if(b)opts.push([b,a]);}
  for(const [b,[cost,ch]] of D){const x=cost*BigInt(p);if(x>U)continue;for(const [mask,a] of opts){const f=b|mask;if(!Q.has(f)||Q.get(f)[0]>x)Q.set(f,[x,[...ch,[p,a]]]);}}
  D=Q;
 }
 let best=null;
 for(const [b,[cost,ch]] of D){let x=cost,l=ch.slice(),k=Math.floor(O.at(-1)/2)+1;for(let j=0;j<J.length&&x<=U;j++)if(!((b>>BigInt(j))&1n)){while(!prime(k))k++;x*=BigInt(k);l.push([k,(k-J[j]%k)%k]);k++;}
  if(x<=U){U=x;best=[x,l];}
 }
 return best&&[String(best[0]),best[1]];
}
function cover(x,word){
  const U=[];let z=0;for(const g of word){for(let v=1;v<g;v++)U.push(x+2*(z+v));z+=g;}
  const ps=new Map(), R=U.map(n=>{const a=[];for(let d=3;d*d<=n;d+=2)if(n%d===0){a.push(d);while(n%d===0)n/=d;}if(n>1)a.push(n);return a;});
  for(let i=0;i<R.length;i++)for(const p of R[i])ps.set(p,(ps.get(p)??0n)|(1n<<BigInt(i)));
  const full=(1n<<BigInt(U.length))-1n,memo=new Map([[0n,[1n,[]]]]);
  function f(x){if(memo.has(x))return memo.get(x);let i=0;while(!(x&(1n<<BigInt(i))))i++;let best=null;
   for(const p of R[i]){let [c,a]=f(x&~ps.get(p));c*=BigInt(p);if(best===null||c<best[0])best=[c,[p,...a]];}
   memo.set(x,best);return best;}
  const [a,F]=f(full);return {mod:String(2n*a),F,U};
 }
function least(n){for(let p=2;p*p<=n;p++)if(n%p===0)return p;return n;}
for(const [x,w,h,ff0,ff1,aa0,aa1] of [
 [3668857,[6,5,4,3,2,6],1,570570,9699690,616786170,616786170],
 [4937,[3,4,3,5,1,2,7,3],3,510510,9699690,510510,9699690],
 [141619,[2,3,4,6,2,7,2,3],1,9699690,9699690,822311490,822311490],
 [141613,[3,2,3,4,6,2,7,2,3],1,9699690,9699690,822311490,822311490]
]){
 const z=[...w,h],H=[0];for(const g of z)H.push(H.at(-1)+2*g);
 for(let j=0;j<=H.at(-1);j++)if((least(x+j)===x+j)!==H.includes(j))throw Error("prime block");
 let t=[],r=z.slice();while(r.length){t.push(r[0]);r=r.slice(1).map((v,j)=>Math.abs(v-r[j]));}
 if(t.slice(1,-2).some(v=>v>1)||t.at(-2)<2||t.at(-1)>1)throw Error("cold extension");
 if(cover(x,w).mod!==String(aa0)||cover(x,z).mod!==String(aa1))throw Error("anchored");
 if(free(w,BigInt(aa0))[0]!==String(ff0)||free(z,BigInt(aa1))[0]!==String(ff1))throw Error("free");
}
```
