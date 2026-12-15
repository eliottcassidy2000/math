# Earliest span-206 consecutive-prime sign twins in both chambers

The [first construction](https://github.com/eliottcassidy2000/each-problem/blob/adc02ee4df94d2eb413f5f29303cf342cc0cfd0a/gilbreath/four-gap-mod30-sharp-consecutive-prime-sign-twins.md) realizes the mod-30 minimum span 206. The first height-62 window in either orientation starts at **9,664,913,777**, and the first reflected height-62 window starts at **10,418,734,517**. The minimizing four-gap patterns in the [full sign-chamber classification](https://github.com/eliottcassidy2000/math/blob/031e4e17b96703315e6a7dfeff0e868e9bd6525d/research/gilbreath_four_gap_full_sign_chambers_mod10_sharp_84_20261215.md) have the following first actual consecutive realizations.

| Gap order | Apex | First start | CRT candidates scanned | After trial filters through 401 | Five strong base-2 passes |
|---|---:|---:|---:|---:|---:|
| (2,70,102,32) | 2 | 1,105,289,747 | 2,516,986 | 149,354 | 7,487 |
| (32,70,102,2) | 62 | 9,664,913,777 | 24,760,310 | 1,436,643 | 41,833 |
| (32,102,70,2) | 2 | 1,759,016,327 | 4,005,678 | 236,557 | 10,591 |
| (2,102,70,32) | 62 | 10,418,734,517 | 26,691,484 | 1,550,215 | 44,744 |

First hot window in each orientation, with its complete prime list:
```
9664913777 9664913809 9664913879 9664913981 9664913983
10418734517 10418734519 10418734621 10418734691 10418734723
```
The forward pair has common residue word (17,19,29,11,13) mod 30 and common signs `++- / -+ / +` (right parent minus left), and the reflected pair has common residue word (17,19,1,11,13) and common signs `+-- / -+ / -`. Each hot interval was independently trial-divided over every odd interior integer, not just the desired marks. This is an earliest-start result for these minimum-span fixtures, not a general prime recurrence statement or a bound on the leading-one wall.

## Why the ordered search certifies earliest start

For each form, the only allowed starting residue mod 30 (once the labels are >5) is 17, by forbidding offsets divisible by 2, 3, or 5. Exceptional starts up to 401 are tested directly, without imposing this class. Build the complete CRT wheel modulo 223,092,870 using all primes through 23. That yields 508,032 addresses for each low form, or 571,536 for each hot form. Visit blocks and addresses within each block in increasing order. Filter further by exact divisibility by primes up to 401. A failed strong base-2 test certifies compositeness; passing never certifies prime. Every surviving marked candidate is settled by exhaustive trial division through its square root. The same trial pass checks all unmarked offsets that are not already ruled out by 2, 3, or 5. Unlike a CRT search prioritized by sparsity of uncovered offsets, this ordering proves the lower cutoff as well as giving witnesses.

## Replay (JavaScript)

```js
function search(B){
const forms=[[0,2,72,174,206],[0,32,102,204,206],[0,32,134,204,206],[0,2,104,174,206]];
const ss=Math.floor(Math.sqrt(B+206)),sv=new Uint8Array(ss+1),pr=[];
for(let d=2;d<=ss;d++)if(!sv[d]){
 pr.push(d);for(let j=d*d;j<=ss;j+=d)sv[j]=1;
}
function exact(n){if(n<2)return false;for(const p of pr){if(p*p>n)break;if(n%p===0)return false;}return true;}
function sprp(n,a){const N=BigInt(n),A=BigInt(a); let D=N-1n,k=0;
 while(!(D&1n)){D>>=1n;k++;}
 let x=1n,b=A;while(D){if(D&1n)x=x*b%N;b=b*b%N;D>>=1n;}
 if(x===1n||x===N-1n)return true;
 for(let i=1;i<k;i++){x=x*x%N;if(x===N-1n)return true;} return false;
}
const guard=pr.filter(p=>p>23&&p<=401), U=401;
const res=[];
for(const z of forms){
 let w=[17],M=30;
 for(const p of [7,11,13,17,19,23]){
  const v=[];for(let k=0;k<p;k++)for(const r of w){const x=r+k*M;
    if(z.every(t=>(x+t)%p))v.push(x);
  }
  w=v;M*=p;
 }
 const guardTab=guard.map(p=>{
    const ok=new Uint8Array(p).fill(1);
    for(const t of z)ok[(p-t%p)%p]=0;return ok;
 });
 const needed=new Set(z), no=[];
 for(let x=2;x<206;x+=2)if(!needed.has(x)&&((17+x)%3)&&((17+x)%5))no.push(x);
 let found=0,hits=0,sm=0,candidates=0;
 function full(n,shortcut){
    if(shortcut){
      for(let i=0;i<guard.length;i++)if(!guardTab[i][n%guard[i]])return false;
      candidates++;
      if(!z.every(t=>sprp(n+t,2)))return false;
      hits++;
    }
    if(!z.every(t=>exact(n+t)))return false;
    if(shortcut){if(no.some(t=>exact(n+t)))return false;}
    else for(let t=1;t<206;t++)if(!needed.has(t)&&exact(n+t))return false;
    return true;
 }
 for(let x=2;x<=U;x++)if(full(x,false)){found=x;break;}
 if(!found)out:for(let b=0;b<=B;b+=M)for(const r of w){
    const n=b+r;if(n<=U)continue;if(n>B)break out;sm++;
    if(full(n,true)){found=n;break out;}
 }
 res.push({z,found,M,w:w.length,sm,candidates,hits});
}
return res;
}
const t=search(2968305553277);
const want=[[1105289747,508032,2516986,149354,7487],[9664913777,571536,24760310,1436643,41833],[1759016327,508032,4005678,236557,10591],[10418734517,571536,26691484,1550215,44744]];
if(JSON.stringify(t.map(r=>[r.found,r.w,r.sm,r.candidates,r.hits]))!==JSON.stringify(want))
 throw Error("ordered wheel replay");
function direct(n){
 if(n%2===0)return n===2;
 for(let d=3;d*d<=n;d+=2)if(n%d===0)return false;
 return n>1;
}
for(const {z,found} of t){
 const got=[];for(let j=0;j<=206;j++)if(direct(found+j))got.push(j);
 if(String(got)!==String(z))throw Error("closed interval replay");
}
```
