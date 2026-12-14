# Transporting a contiguous Gilbreath witness to later endpoints

The [terminal-rank calculation](https://github.com/eliottcassidy2000/math/commit/b06e91be43073ee62ade4f5a9bcce7764f64383a) shows that prefix information alone cannot force the entire deep band at arbitrary later endpoints. This companion shows exactly how a *measured* band can nevertheless be transported to a structured set of later endpoints, even with no knowledge of the new endings.

Write c^(n)_d=Delta^d b_(n−d), where b_i is the mod-4 ending bit. For d>=2 the normalized gap-antidiagonal depth d−1 has parity c_d. The local identity
     
    c^(n)_d = c^(n+1)_d XOR c^(n+1)_(d+1)

gives, for h>=0,
     
    c^(n)_d = XOR over i submask of h of c^(n+h)_(d+i).

Thus if a measured contiguous interval [A,B] of depth-labels d at endpoint n contains K odd cells, the enlarged contiguous interval [A,B+h] at n+h contains at least ceil(K/2^popcount(h)) odd cells. Each older odd cell needs a later witness; no later witness can serve more older sites than there are submasks of h. The bound preserves location in an interval, unlike a count in periodic phase classes. It is insensitive to the newly appended inputs. The depth labels are shifted by one from the normalized gap array; the trivial depth-zero toggle never enters if A>=2.

In particular if A>=ceil((n+h)/2)+1, this lower bound lands inside the *paying band* of [Section 10 of the growing-wheel preprint](https://arxiv.org/html/2612.17568v1#S10). A single dyadic jump costs at most a factor of two in the count, even if it moves thousands of sites.

## Permanent certificate from an actual prime anchor

At n=32,768 normalized gaps, an exact binary Pascal transform of the first n+1 odd-prime endings has **4,112** odd cells in depth labels d=24,577,...,32,768. Consequently at each later endpoint n+h with 1<=h<=16,384 and popcount(h)<=5, at least 129 cells are odd in the contiguous paying band. There are 3,473 such endpoints, and the dyadic offsets individually certify at least 2,056 odd cells. The bound applies to every odd extension of the first n+1 sites. On the actual prime extension to n=49,152 (prime 600,727), the largest normalized gap anywhere so far is 56, so those 3,473 endpoints meet the preprint's odd-cell budget with room to spare. This does not prove the deep height cap at the transported endpoints, or anything about endpoints with too many new binary digits.

Replay computes the prime tape, the exact source Pascal count, and the finite list of eligible offsets. It does not have to construct any of the later triangles.
```js
const assert=require('node:assert/strict'),n=32768,N=49152,L=670000;
const s=new Uint8Array((L>>1)+1),p=[];
for(let x=3;x*x<=L;x+=2)if(!s[x>>1])for(let j=x*x;j<=L;j+=2*x)s[j>>1]=1;
for(let x=3;x<=L&&p.length<=N;x+=2)if(!s[x>>1])p.push(x);
let D=0;for(let i=1;i<=N;i++)D=Math.max(D,(p[i]-p[i-1])/2-1);
const b=p.slice(0,n+1).reverse().map(x=>(x>>1)&1);
for(let k=1;k<=n;k<<=1)for(let i=0;i<=n;i++)if(i&k)b[i]^=b[i^k];
const K=b.slice(24577).reduce((a,x)=>a+x,0);
let endpoints=0;for(let h=1;h<=16384;h++){let w=0;for(let z=h;z;z&=z-1)w++;if(w<=5)endpoints++;}
assert.deepEqual([p[N],D,K,endpoints],[600727,56,4112,3473]);
```
