# Exactly two minimum-cap guard classes in the q=13 template

[Lagrange proved that the smallest largest guard prime is 89](https://github.com/eliottcassidy2000/math/blob/36b5961dc14b57bd5e91604136ff086187d749c7/research/lagrange-gilbreath-q13-guard-exact-largest-prime-89.md), and that every prime through 89 is necessary at this cap. This improves [Gauss's 26-prime construction through 109](https://github.com/eliottcassidy2000/math/blob/b40bbbf8858225a7424115f208a8987edcb61d7e/research/gauss-gilbreath-q13-small-explicit-consecutive-template-guard.md). There are **exactly two** start classes modulo the primorial through 89, for the fixed orientation of the 16 marked offsets and one safe class per prime. In ascending order their representatives and common modulus are
```
16948012427195746866684298124093323
17032954325921387893192824325317433

M = 23768741896345550770650537601358310.
```
The larger is Lagrange's. Its smaller companion is not obtained by changing a single guard: the assignments agree at 22 primes but swap the responsibility of 67 and 71:
```
                67        71
smaller class   33        24
larger class    32        21
```
Here entries are covered **offset** residues; the start has their negatives. Removing those two primes leaves exactly the offsets 166 and 234 uncovered. At moduli 67 and 71 the first of these has residues 32 and 24, and the second 33 and 21. Both bijections complete the guard. This is a named two-way matching, not a CRT ambiguity when the classes have already been fixed.

## Independent exhaustive count

At 2,3,5,7 put in the unique safe classes (these four primes are necessary by Lagrange's deletion audit). That leaves 53 holes. Process the remaining primes in numerical order. For each prime, enumerate each safe class that meets the currently uncovered set, and optionally omit the prime. A branch can be dropped if the sum of remaining maximal marginal hits is less than the number of holes. Tighten it by replacing the capacity of the current prime by the actual number of holes its candidate class covers. The sum can overcount overlapping hits, which is safe in an upper bound. Memoize only *impossible* (next prime, uncovered set) states; memoizing successful states as visited would silently merge distinct CRT assignments. A residue that covers no new hole can be omitted without affecting the cover. Since every prime is necessary at cap 89, no actual cap-89 certificate is missed by identifying such a residue with omission. At cap 83 allowing omission is enough to check infeasibility. Both CRT representatives above are independently tested against every offset.

The two integer masks in the replay carry the 53 remaining named holes. The count is 0 through 83 after 936 nodes and 2 through 89 after 37,925 nodes, with the displayed ordering and safe omission branches.

```js

const A=[0,28,58,60,64,96,130,136,144,180,214,220,228,264,298,304];
const F=[[2,1],[3,2],[5,2],[7,6]];
const H=Array.from({length:305},(_,i)=>i).filter(i=>!A.includes(i)&&!F.some(([p,r])=>i%p===r));
const prime=p=>{for(let d=2;d*d<=p;d++)if(p%d===0)return false;return p>1};
const pop32=z=>{z=z-((z>>>1)&0x55555555);z=(z&0x33333333)+((z>>>2)&0x33333333);return (((z+(z>>>4))&0x0f0f0f0f)*0x01010101)>>>24};
const pop=(l,h)=>pop32(l)+pop32(h);
function count(cap,exclude=[]){
 const P=Array.from({length:cap-10},(_,i)=>i+11).filter(p=>prime(p)&&!exclude.includes(p));
 const O=P.map(p=>{
 const bad=new Set(A.map(a=>a%p)), M=new Map();
 H.forEach((x,i)=>{const r=x%p;if(bad.has(r))return;const o=M.get(r)||{p,r,l:0,h:0};if(i<32)o.l|=1<<i;else o.h|=1<<(i-32);M.set(r,o)});
 return [...M.values()].sort((a,b)=>pop(b.l,b.h)-pop(a.l,a.h)||a.r-b.r);
 });
 const max=O.map(n=>n.length?pop(n[0].l,n[0].h):0);
 const S=[];S[P.length]=0;for(let j=P.length-1;j>=0;j--)S[j]=S[j+1]+max[j];
 let nodes=0;const C=O.map(()=>new Map()),wins=[],path=[];
 function go(j,l,h){
  nodes++;
  if(j===P.length){if(l||h)return 0;if(wins.length<6)wins.push([...F,...path]);return 1}
  const key=l+':'+h;
  const d=C[j].get(key);if(d===0)return 0;
  const need=pop(l,h);let U=S[j];if(U<need){C[j].set(key,0);return 0;}
  const all=[];
  for(let k=j;k<P.length;k++){let b=0;for(const o of O[k]){let c=pop(o.l&l,o.h&h);if(c>b)b=c;if(b===max[k])break}all.push(b);U-=max[k]-b;if(U<need){C[j].set(key,0);return 0}}
  let n=0;
  for(const o of O[j]){const a=o.l&l,b=o.h&h,g=pop(a,b);if(!g||U-all[0]+g<need)continue;
   path.push([o.p,o.r]);n+=go(j+1,l^a,h^b);path.pop();
  }
  if(U-all[0]>=need)n+=go(j+1,l,h);
  if(!n)C[j].set(key,0);return n;
 }
 const n=go(0,-1,(1<<(H.length-32))-1);
 return {cap,n,wins,nodes};
}

const low=count(83),hi=count(89);
if(low.n!==0||low.nodes!==936||hi.n!==2||hi.nodes!==37925)throw Error("wrong census");
function crt(G) {
 let x=0n,M=1n;
 for(const [p,r] of G){const q=BigInt(p);while((x+BigInt(r))%q)x+=M;M*=q}
 for(let i=0;i<=304;i++)if(A.includes(i)===G.some(([p,r])=>i%p===r))throw Error("bad guard");
 return [String(x),String(M)];
}
if(JSON.stringify(hi.wins.map(crt))!==JSON.stringify([["16948012427195746866684298124093323","23768741896345550770650537601358310"],["17032954325921387893192824325317433","23768741896345550770650537601358310"]]))throw Error("wrong CRT");
```

The two classes cover all unmarked offsets but do not prove simultaneous primality at the sixteen marks. That step still uses Dickson's conjecture. No claim is made about minimum modulus or minimum number of guards when primes larger than 89 are allowed.
