# Exact three-block maxima through width 4096 via the mandatory low-wheel divisor

Continue [the two-local-hit three-block model](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md): source letters 1,5,t with t free, unit filler modulo 3, common left mark, positive even C,K, a strict local depth-b first hit on each of the first two seams, and all 3b+1 joint offsets admissible on every prime wheel.

Let P be the product of primes through b+1. At every dyadic width 16 through 4096, the unique optimum has F=C+5K=P and t=13, with an alternating/full/alternating mask word. Let Q be the forced low-wheel divisor at t=13 defined below. The exact optimum is H=2P+dQ, with C=P−5K, K=(P+dQ)/8. This representation is compact even when the physical gaps have thousands of digits.

| b | offset above floor(P/(8Q)) in units of Q | d |
|---:|---:|---:|
| 16 | 2 | 13 |
| 32 | 6 | 47 |
| 64 | 23 | 179 |
| 128 | 9 | 71 |
| 256 | 69 | 547 |
| 512 | 19 | 145 |
| 1024 | 1368 | 10939 |
| 2048 | 376 | 3005 |
| 4096 | 4057 | 32449 |

For example at width 32 the largest gap is **404,616,101,890** and K/Q=343. These are genuine multi-wheel optima, not consecutive-prime realizations or hits at a single original wall.

## Why only a short ordered scan is needed

The full middle block forces P|F. At any p≤b+1 with p≠3, the joint offsets at fixed t reduce, when p does not divide K, to the model F=0, K=1 modulo p: all original offsets are a common unit K times those offsets. Define Q(t) as the product of those primes p for which that normalized wheel fills. Hence Q(t)|K is both necessary and sufficient to clear *all* low wheels other than 3. Modulo 3, K must be a unit, C≡K, and the specified masks for t≠0 modulo 3 leave a hole. Parity is included in Q(t). Every prime bigger than 3b+1 is automatic. The only wheels left for a literal replay are b+1<p≤3b+1.

The first hits require F/8<K<F/5 and H=F+(t−5)K>2F. The table supplies a legal t=13 witness H<19P/8, hence F=P in any competitor. A full last block would force P|H and therefore H≥3P, so the last mask must be alternating, with t≡1 modulo 3. The first-hit inequalities force t≥11, hence the first possible t is 13; t≥16 would cost H>19P/8. This leaves exactly t=13, and K is tested in strictly increasing Q-multiples above P/8. The first success is the unique optimum. Any hypothetical input with identical largest gap is thus included; the low-wheel reduction is exact, not a probabilistic filter.

## BigInt replay

```js

const prime=n=>{for(let d=2;d*d<=n;d++)if(n%d===0)return false;return n>=2};
function one(b){const ps=Array.from({length:3*b},(_,i)=>i+2).filter(prime),PL=ps.filter(p=>p<=b+1),PH=ps.filter(p=>p>b+1),P=PL.reduce((p,q)=>p*q,1);
const mod=(n,p)=>(n%p+p)%p;
function fullMask(p,F,K,t){
 let z=0, seen=new Uint8Array(p),ct=1;seen[0]=1;
 for(let j=0;j<3*b;j++){
 const step=j<b?(j&1?F-5*K:F-4*K):j<2*b?F:((t%3===2||!(j&1))?F+(t-5)*K:F-5*K);
 z=mod(z+step,p);if(!seen[z]){seen[z]=1;if(++ct===p)return true;}
 }
 return false;
}

const B=PL.reduce((p,q)=>p*BigInt(q),1n);

const t=13, Q=PL.filter(p=>p!==3&&fullMask(p,0,1,t)).reduce((p,a)=>p*BigInt(a),1n);
const base=B/(8n*Q), missing=PL.filter(p=>Q%BigInt(p)!==0n);
for(let e=1n;e<=100000n;e++){
 let j=base+e,K=j*Q,H=B+8n*K;
 if(5n*K>=B)throw Error("interval");
 if(K%3n===0n)continue;
 if(PH.some(p=>{let pp=BigInt(p);return fullMask(p,Number(B%pp),Number(K%pp),t)}))continue;
 if(8n*H>=19n*B)throw Error("only t13 search not exhaustive");
 return [b,String(e),String(8n*j-B/Q),missing];
}
throw Error("no cap");}

const got=[16,32,64,128,256,512,1024,2048,4096].map(b=>one(b).slice(0,3));
if(JSON.stringify(got)!=='[[16,"2","13"],[32,"6","47"],[64,"23","179"],[128,"9","71"],[256,"69","547"],[512,"19","145"],[1024,"1368","10939"],[2048,"376","3005"],[4096,"4057","32449"]]')throw Error(JSON.stringify(got));
console.log(got);

```
