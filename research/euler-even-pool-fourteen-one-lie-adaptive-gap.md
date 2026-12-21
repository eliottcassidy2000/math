# The fourteen-name one-lie gap is between fixed and adaptive reads

At fourteen hidden names the exact adaptive budgets are **7** for the name and **9** for name plus global reversal. This compares with the [fixed unsigned deficit-two budget of 8](slab-hamming-deficit-two-zero-sum-hole-obstruction.md). The unsigned lower bound is immediate from 14·7>64 at six reads. The signed depth-eight case passes the unrestricted transcript bound (28·9=252≤256) but fails the actual query recursion. This does not use the fixed-bank hole estimate for adaptive trees.

The legal queries are nonempty proper even pools, modulo complement since exchanging the answer labels is harmless. A state has two disjoint bit masks for hypotheses that have used zero or one lie. For unsigned decoding the counts of these masks suffice up to relabeling. In the signed problem the histogram of the nine ordered pairs of inconsistency levels suffices, since it preserves both sides of each name. The loop eliminates equivalent candidate children but checks all inequivalent choices needing consideration. It can also generate a strategy: in a labelled state take the first pool with two winning successors. The same logical pool can use a fresh physical comparison; every pool has at least 32 copies for fourteen names by the binomial formula and elementary central-binomial bound in the [window proof](euler-slab-even-pools-one-lie-hamming-windows.md).

```js
function solve(n,signed,D){
const F=(1<<n)-1;
const pc=x=>{x-=(x>>>1)&0x55555555;x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0xf0f0f0f)*0x1010101)>>>24};
const P=[];for(let p=1;p<F;p++)if(pc(p)%2===0&&(p&1))P.push(signed?p|((F^p)<<n):p);
const N=signed?2*n:n, all=(1<<N)-1;
const memo=new Map(),w=(a,b,d)=>pc(a)*(d+1)+pc(b);
function key(a,b,d){const h=i=>a>>i&1?0:b>>i&1?1:2;
if(!signed)return [d,pc(a),pc(b)].join();
const c=Array(9).fill(0);for(let i=0;i<n;i++)c[3*h(i)+h(i+n)]++;
return d+":"+c.join();
}
function win(a,b,d){
if(pc(a|b)<=1)return true;
if(!d||w(a,b,d)>2**d)return false;
const k=key(a,b,d);if(memo.has(k))return memo.get(k);
const op=[], seen=new Set;
for(const p of P){const q=all^p,x=a&p,y=(b&p)|(a&q),u=a&q,v=(b&q)|(a&p),X=w(x,y,d-1),Y=w(u,v,d-1);
if(Math.max(X,Y)>2**(d-1))continue;
const k=[key(x,y,d-1),key(u,v,d-1)].sort().join("|");if(seen.has(k))continue;seen.add(k);op.push([Math.max(X,Y),x,y,u,v]);
}
op.sort((l,r)=>l[0]-r[0]);
const ok=op.some(([_,x,y,u,v])=>win(x,y,d-1)&&win(u,v,d-1));memo.set(k,ok);return ok;
}
return win(all,0,D);
}
if(solve(14,false,6)||!solve(14,false,7)||
   solve(14,true,8)||!solve(14,true,9))
  throw Error("certificate failed");
```

This is the marked 13-dimensional slab and its even-pool observation model. No assumption of arbitrary odd pools is made.
