# Forcing the third block to be full: exact two-hit cap through width 512

Use an alternating block on letter 1 and then a full block on letter 5; require an additional *full* block on a freely chosen third letter a. There is one common origin, positive even C,K with 3 not dividing C, and two independent local left anchors, at the beginning of the first and second blocks. Each must first exceed its own starting gap at depth b. The width-eight answer [1050 was known](https://github.com/eliottcassidy2000/math/blob/f1b27b2f393476b12bb2e7f849d66960129bf524/research/gilbreath-mixed-seam-third-mask-exact-letter-classes-and-full-optimum.md). The same model now has these sharp minima, as multiples of P=product of primes at most b+1. The unrestricted last mask is often much cheaper.

| width b | sharp largest gap / P | middle gap / P | third letter |
|---:|---:|---:|---:|
| 8 | 5 | 1 | 26 |
| 16 | 19 | 5 | 26 |
| 32 | 11 | 5 | 14 |
| 64 | 474 | 67 | 38 |
| 128 | 393 | 36 | 68 |
| 256 | 358 | 157 | 14 |
| 512 | 514 | 3 | 1154 |

The listed parameters are unique in this model. At width 1024 the scan excludes all heights at most 800P (no exact minimum claimed there). There is no claim of a consecutive-prime realization or a second hit on the original left edge. The second hit here is at the mark starting the middle block.

## Exact quotient coordinates

Let Q be the product of primes at most b/2+1 other than 3, and B=P/(3Q). The two full gaps are F=mP and H=nP: otherwise the corresponding b+1 successive addresses fill a small wheel. The first block's paired return 2C+K=2F−9K forces Q|K. Modulo 3 the shapes force K=C nonzero and a≡2. Write a=5+3v. The original scale and filler are recovered uniquely:
```
K = Q · (n−m) B / v
C = mP−5K.
```
The exact scalar checks are n>2m, 5(n−m)<3mv<8(n−m), v dividing (n−m)B, and 3 not dividing (n−m)B/v. The first is the strict second hit H−F>F. The double inequality is exactly 0<C<3K, simultaneously positivity and the strict first local hit. The unit mod 3 condition then fixes the correct alternating/full masks. Remaining admissibility is a finite wheel check through 3b+1.

## Short necessary seam test; a bound without scanning C or K

Let p>b+1, let l=p−b−1, and suppose p divides neither m nor n. Translate the seam joining the two full blocks to the origin. The middle block contributes −mP·[0,b]; its omitted residues are mP·[1,l]. The last block contributes nP·[0,b]; its omitted residues are −nP·[1,l]. The two sets of omissions intersect iff
```
m x + n y = 0 mod p,    1≤x,y≤l .
```
This condition ignores the initial alternating block and so is necessary, not by itself sufficient. Checking it at the smallest prime above b+1 rejects many candidates without constructing their tape. It implies n>2p/(3l): if n were no larger, m<n/2 would make the sum strictly between zero and p; also n<p ensures neither factor can vanish mod p in this argument. This obstruction depends on the signed seam rather than merely counting each block's support independently.

The replay works with integer divisibility; it uses BigInt for the primorials and physical gaps. The smaller numerical parameters and wheel tests in the displayed range are exact.

```js
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const ps=n=>Array.from({length:n-1},(_,j)=>j+2).filter(prime);
const prod=p=>p.reduce((m,q)=>m*BigInt(q),1n);
function test(b,C,K,t,p){
 const a=Number(C%BigInt(p)),x=Number(K%BigInt(p));let z=0;const S=new Uint8Array(p); S[0]=1;let size=1;
 for(let i=0;i<3*b;i++){
  let w=i<b?(i%2===0?a+x:a):i<2*b?a+5*x:a+t*x;
  z=(z+w)%p;if(!S[z]){S[z]=1;if(++size===p)return false;}
 }
 return true;
}
function opt(b,max){
 const P=prod(ps(b+1)),Q=prod(ps(b/2+1).filter(p=>p!==3)),B=P/(3n*Q),P1=ps(3*b+1).filter(p=>p!==3&&Q%BigInt(p)!==0n);
 const p0=P1.find(p=>p>b+1),d=p0-b-1;const okay=new Uint8Array(p0);const inv=new Uint32Array(p0);inv[1]=1;for(let i=2;i<p0;i++)inv[i]=(p0-(Math.floor(p0/i)*inv[p0%i])%p0)%p0;for(let x=1;x<=d;x++)for(let y=1;y<=d;y++)okay[(p0-(x*inv[y])%p0)%p0]=1;const hist={},before=[];const rr=[],vv=[];function gcd(a,b){return b?gcd(b,a%b):a;}function v3(a){let z=0;while(a%3===0){a/=3;z++;}return z;}for(let i=1;i<=3*max;i++){rr[i]=i/gcd(i,Number(B%BigInt(i)));vv[i]=v3(i);}
 for(let n=3;n<=max;n++){
  let wins=[],count=0;
  for(let m=1;2*m<n;m++){
   if(n%p0&&m%p0&&!okay[n%p0*inv[m%p0]%p0])continue;let diff=n-m, a3=vv[diff];
   for(let v=Math.floor(5*diff/(3*m))+1;3*m*v<8*diff;v++){
    if(diff%rr[v]!==0||a3!==vv[v])continue; const W=B*BigInt(diff);
    const K=Q*(W/BigInt(v)),C=P*BigInt(m)-5n*K,t=5+3*v;count++;
    const bad=P1.find(p=>!test(b,C,K,t,p));
    if(bad)hist[bad]=(hist[bad]??0)+1;else wins.push([m,t,String(C),String(K)]);
   }
  }
  before.push(count);
  if(wins.length)return {b,P:String(P),Q:String(Q),n,max:String(P*BigInt(n)),wins,before,hist};
 }
 return {b,before,hist};
}

const A=[8,16,32,64,128,256,512,1024].map(b=>opt(b,800));
const wanted="5,19,11,474,393,358,514,";
if(A.map(a=>a.n??"").join()!==wanted)throw Error("height table");
const b=A.map(a=>[a.b,a.n,a.wins?.map(q=>q.slice(0,2))]);
if(JSON.stringify(b)!=="[[8,5,[[1,26]]],[16,19,[[5,26]]],[32,11,[[5,14]]],[64,474,[[67,38]]],[128,393,[[36,68]]],[256,358,[[157,14]]],[512,514,[[3,1154]]],[1024,null,null]]")throw Error("witness table");
console.log(b);
```

Archive analogies: Berggren marked torsor counts require pulling a target back to its source; wrapped-gamma phase charts keep finite residue fibers; Roth carry can pass rational generation but fail a marked integral read. Here the short congruence is only a gate; the complete initial block still has to fit the same omitted residue.
