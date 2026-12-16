# Two local Pascal first hits: sharp free-letter caps through width 2048

For the ordered letters 1, 5, and a freely chosen positive integer d, use three width-b Pascal masks with a common first marked address. The filler C and scale K are positive even integers with 3 not dividing C. Require joint admissibility of the 3b+1 offsets, and require two separate first exceedances, one from each of the first two block starts, both exactly b rows down and relative to that block's first entry. This is the [two-local-hit model](https://github.com/eliottcassidy2000/math/blob/6bf2aa626c29a3db2239e20eb684d9b1631b1ea5/research/gilbreath-three-mixed-masks-two-local-first-hits.md); the earlier order alternating/full/full construction with last letter 2 only imposed the first hit.

**Exact result.** At b=32,64,128,256,512,1024,2048 the optimum is unique, with masks alternating/full/alternating and d=13. Let P be the product of primes up to b+1. Define D as 2 times the product of odd primes p≠3, p≤b+1, at which the five progressions below fill when (C,K)=(-5,1) modulo p. Then the smallest largest gap is **2P + eD**, with the following e:
 
| b | 32 | 64 | 128 | 256 | 512 | 1024 | 2048 |
|---|---:|---:|---:|---:|---:|---:|---:|
| e | 47 | 179 | 71 | 547 | 145 | 10,939 | 3,005 |

The unique C,K are K=(P+eD)/8, C=P−5K. For instance b=32 has exact maximum gap 404,616,101,890, and b=64 has 236,521,249,174,619,614,635,430. At b=2048 the strict lower barrier 2P misses by less than 10^-155 in relative terms. This is a finite exact theorem at the listed widths, not a conjectured asymptotic or a consecutive-prime realization.

## Why the free letter is forced near the barrier

On the ternary wheel, a unit filler permits just two types of widths at least four: full with marked step zero, or alternating with marked step the negative of the filler. In a proper Pascal mask there are at least two unmarked steps; if the marked step is zero, those unit steps fill the wheel. If both types of steps are nonzero, two successive equally signed steps fill the wheel. Thus the first two letters force alternating/full and K=C mod 3; the common first mark fixes the alternating phase. The third letter must be 1 mod 3 (alternating) or 2 mod 3 (full). These blocks have zero return mod 3 and miss a common class.

Put F=C+5K (the middle gap) and H=C+dK. The exact left reads after the first step in the alternating cone are zero up to depth b−1, where applicable: the first difference is K and the terminal marked change yields 4K at depth b. In the full cone the left reads before b are zero after depth zero, and the final marked change yields |d−5|K. Consequently the first hit needs K>F/8; the second needs d>10 and H>2F. Positivity of C imposes K<F/5.

The middle full block by itself forces P|F. If **H<19P/8**, then F=P since H>2F. A full last block would impose P|H, impossible in (2P,19P/8). Among alternating letters d>10, only 13 can fit: d≥16 would give H≥P+11K>19P/8. Thus any witness below that threshold reduces the *free* optimum to the single form F=P, d=13, where H=P+8K. This reduction does not assume that such a witness exists for every b.

## Five progression test and bounded search

Write k=b/2, A=2C+K, B=2C+13K, u=kA and v=u+bF. All offsets, including the shared seams, are exactly the union of:
```
iA                    (0 ≤ i ≤ k)
iA+C+K                (0 ≤ i < k)
u+iF                  (0 ≤ i ≤ b)
v+iB                  (0 ≤ i ≤ k)
v+iB+C+13K            (0 ≤ i < k).
```
For odd p≤b+1 other than 3 the case F=P fixes C=-5K mod p. A unit K merely permutes residues, and a zero K collapses all offsets. Hence exactly those wheels that fill at (-5,1) require K to be divisible by p. Including parity this is precisely the factor D. At p=3 require K be a unit, which gives the common ternary hole. The remaining wheels are b+1<p≤3b+1. Larger primes cannot fill by cardinality. Avoiding all these wheels is sufficient for admissibility: the Chinese remainder theorem chooses one origin for the entire concatenation, not a new origin at each seam.

Set J=P/D and write K=tD. Starting at floor(J/8)+1, test t in increasing order, with 5t<J and t not divisible by 3. Only the remaining wheels need testing. The first surviving t gives e=8t−J. The replay below tests all earlier candidates, checks the threshold that eliminates all other letters, and independently checks each winner by walking the actual gaps modulo every relevant prime. No large prime factorization is needed.

```js
function primes(n) {
 return Array.from({length:n-1},(_,i)=>i+2).filter(p=>{
  for(let q=2;q*q<=p;q++)if(p%q===0)return false;
  return true;
 });
}
const mod=(x,p)=>(x%p+p)%p;
function fills(b,p,c,t) {
 const A=mod(2*c+t,p), F=mod(c+5*t,p), B=mod(2*c+13*t,p);
 const k=b/2,u=mod(k*A,p),v=mod(u+b*F,p), S=new Set();
 for(let i=0;i<=k;i++){
  S.add(mod(i*A,p)); S.add(mod(v+i*B,p));
  if(i<k){S.add(mod(i*A+c+t,p)); S.add(mod(v+i*B+c+13*t,p));}
 }
 for(let i=0;i<=b;i++)S.add(mod(u+i*F,p));
 return S.size===p;
}

const prod=ps=>ps.reduce((a,p)=>a*BigInt(p),1n);
for (const [b,e] of [[32,"47"],[64,"179"],[128,"71"],[256,"547"],[512,"145"],[1024,"10939"],[2048,"3005"]]) {
 const ps=primes(3*b+1), small=ps.filter(p=>p<=b+1);
 const P=prod(small), D=prod(small.filter(p=>p===2 || p!==3&&fills(b,p,-5,1)));
 const J=P/D, target=BigInt(e);
 if ((J+target)%8n!==0n || 8n*(2n*J+target)>=19n*J) throw Error("threshold");
 const wheels=ps.filter(p=>p>b+1).map(p=>[p,BigInt(p),Number(J%BigInt(p))]);
 let win=null;
 for(let t=J/8n+1n;8n*t-J<=target&&5n*t<J;t++){
  if(t%3n===0n)continue;
  if(wheels.every(([p,q,F])=>{
   const K=Number(t%q);
   return !fills(b,p,F-5*K,K);
  })){ win=t; break; }
 }
 if(win===null || 8n*win-J!==target)throw Error("minimum "+b);
 const K=D*win,C=P-5n*K;
 for(const p of ps){
  const c=Number(C%BigInt(p)),s=Number(K%BigInt(p));
  let x=0;const seen=new Set([x]);
  for(let i=0;i<3*b;i++){
   const a=i<b?(i%2===0?1:0):i<2*b?5:(i%2===0?13:0);
   x=mod(x+c+a*s,p);seen.add(x);
  }
  if(seen.size===p)throw Error("independent replay "+[b,p]);
 }
}
```
