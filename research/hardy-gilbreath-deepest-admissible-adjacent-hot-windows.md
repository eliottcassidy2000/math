# Deepest hot cones that remain hot after advancing one prime

Use the [bounded-gap table](https://github.com/eliottcassidy2000/abstract-structures/blob/8adfd61b83dc54e264cd5baee07f0570217391ce/abstract-concepts/gilbreath-two-long-gaps-and-unbounded-separated-gap-cutoffs.md): an entire block has at most two ordinary gaps greater than 8, and the cap is 10, 12, or 14. A width w cone has w half-gaps and apex at depth w−1. Here the test is that both adjacent width-w windows in one common width-(w+1) block are hot (height greater than 1), *at that depth*. This is different from asking for a first ever hot apex from depth zero.

| ordinary cap | maximum adjacent hot width | maximal-depth wheel classes in the union | both apices |
|---|---:|---:|---:|
| 10 | 22 | 2 | 2, 2 |
| 12 | 23 | 8 | 2, 2 |
| 14 | 27 | 6 | 2, 2 |

These are exact for arithmetic admissibility. In particular at cap 14 there are **zero pairs at width 26**, but six at width 27. The single-window hot-parent recursion is monotone as an exclusion test; the same-width adjacent-pair condition is not.

An explicit cap-14 union half-gap word is
```
2,1,2,4,3,2,3,1,2,3,4,3,2,3,4,3,2,1,2,6,7,2,3,3,4,3,2,3
```
Its physical span is 160 and its start class is 3358 modulo 15015. Take the odd lift of that start class and choose avoiding residues independently at all other primes up to the number of sites. For each unmarked odd address assign a distinct guard prime larger than the span and impose by CRT that the address is divisible by its guard. None of those guards hits a required address. For sufficiently large simultaneous prime values the guarded interlopers are proper composites; even interlopers are automatic. Thus under the linear-forms prime-tuples conjecture this is an explicit gap word realized by infinitely many **consecutive** prime blocks. This does not exhibit an unconditional prime realization at depth 26.

If instead both adjacent windows must have their **first** hot apex at the same strictly positive depth, starting the count at depth zero, that is impossible for odd consecutive primes above three: the two initial half-gaps would both have to be one, giving a three-prime progression with step two, which occupies all residues mod three. A first-crossing comparison after a stipulated warm-up is yet another condition.

## Finite actual-prime exclusion for the cap-12 terminal pair

None of the eight cap-12 width-23 pair classes occurs on an actual consecutive block whose endpoints are ≤10^15. The union test leaves exactly 4,349 starts through the 127 wheel, using the same lifting method as the [single-window exclusions](https://github.com/eliottcassidy2000/abstract-structures/blob/1c94e9e8f3b49d2551a9f50eb8016c4b913d0a9f/abstract-concepts/gilbreath-two-gap-terminal-prime-exclusion-through-quadrillion.md). Every one fails a base-two strong compositeness test at some required prime. All starts at most 127 are checked separately in the full small-prime list, without an admissibility assumption, since a required site can equal a wheel prime. The other two maximal pair widths already exceed the corresponding finite single-window bounds. Shallower actual examples, such as [the width-12 block](https://github.com/eliottcassidy2000/math/blob/0935cfe4e0ce0834476944f72b2de32603ee1ff3/research/riemann-gilbreath-real-prime-translated-hot-cones.md), do not contradict this.

## Replay

The hot-parent generator retains each single hot word with its start residue. For each width-w word, attach one allowed half-gap and look up the width-w suffix with its shifted start. Check the exception budget and prime residues of the **union**, not just the two windows separately. The union has at most 29 sites here, so no untested larger prime can be exhausted. Exhaust all single-window rows through their empty stopping point; testing only until the first empty pair row would miss the cap-14 maximum.

```js
const W=15015, large=[17,19,23,29,31];
const unit=Array.from({length:W},(_,x)=>[3,5,7,11,13].every(p=>x%p));
function solve(C,K,S){
  let F=new Map();
  for(let r=0;r<W;r++)if(unit[r])for(let h=2;h<=C;h++){
    const s=(r+2*h)%W;
    if(unit[s])F.set(r+':'+h,[r,s,+(h>4),[h]]);
  }
  for(let n=2;n<=33;n++){
    const G=new Map(),seen=new Set();
    function add(r,s,k,a){
      const key=r+':'+a.join(',');
      if(seen.has(key))return; seen.add(key);
      const b=a.slice();
      for(let j=n-1;j>0;j--)for(let i=0;i<j;i++)b[i]=Math.abs(b[i]-b[i+1]);
      if(b[0]<=1)return;
      for(const p of large)if(n+1>=p){
        let r=0,m=1n;
        for(const h of a){r=(r+h)%p;m|=1n<<BigInt(r);}
        if(m===(1n<<BigInt(p))-1n)return;
      }
      G.set(key,[r,s,k,a]);
    }
    for(const [r,s,k,a] of F.values())for(let h=1;h<=(k>=K?4:C);h++){
      const l=(W+r-2*h)%W,b=(s+2*h)%W,j=k+ +(h>4);
      if(unit[l]&&(h<=4||a.slice(0,S-1).every(x=>x<=4)))add(l,s,j,[h,...a]);
      if(unit[b]&&(h<=4||a.slice(Math.max(0,a.length-S+1)).every(x=>x<=4)))add(r,b,j,[...a,h]);
    }
    if(!G.size)return [n-1,F.size];
    sticky(C,n,G);
    F=G;
  }
  throw Error('no cutoff at the declared horizon');
}

const keep={},rows={};
const apex=a=>{a=a.slice();for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0];};
function sticky(C,n,G){
 const hits=[];
 for(const [r,s,k,a] of G.values())for(let h=1;h<=C;h++){
  if(k+(h>4)>2)continue;
  const b=[...a.slice(1),h],next=(r+2*a[0])%W;
  if(!G.has(next+":"+b.join(",")))continue;
  const q=[...a,h],P=[0];for(const g of q)P.push(P.at(-1)+2*g);
  if(large.some(p=>new Set(P.map(v=>v%p)).size===p))continue;
  hits.push({r,q,H:[apex(a),apex(b)]});
 }
 (rows[C]??=[]).push([n,hits.length]);
 if(hits.length)keep[C]=[n,hits];
}
for(const C of [5,6,7])solve(C,2,1);
if([5,6,7].map(C=>[keep[C][0],keep[C][1].length].join(":")).join()!=="22:2,23:8,27:6")throw Error("maxima");
if(rows[7].find(z=>z[0]===26)[1]!==0)throw Error("width 26");
console.log(rows,keep);

function finite(hits,X=10**15){
const lift=[17,19,23,29,31,37],check=[41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127],counts=[];
function primeSmall(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
function base2(z){let N=BigInt(z),d=N-1n,k=0;while(!(d&1n)){d>>=1n;k++;}let a=2n,x=1n;
 for(;d;d>>=1n,a=a*a%N)if(d&1n)x=x*a%N;
 if(x===1n||x===N-1n)return true;while(--k>0){x=x*x%N;if(x===N-1n)return true;}return false;}
for(const {r,q} of hits){
 const P=[0];for(const h of q)P.push(P.at(-1)+2*h);
 const small=[];
 for(let n=3;n<=127;n+=2)if(P.every(d=>primeSmall(n+d))){let ok=true;for(let j=0;j<P.at(-1);j+=2)if(!P.includes(j)&&primeSmall(n+j))ok=false;if(ok)small.push(n);}
 const mask=p=>{const a=new Uint8Array(p).fill(1);for(const d of P)a[(p-d%p)%p]=0;return a;};
 let B=30030,V=[r%2?r:r+15015];for(const p of lift){const a=mask(p),W=[];for(let k=0;k<p;k++){const z=k*B;for(const v of V)if(a[(v+z)%p])W.push(v+z);}V=W;B*=p;}
 const A=check.map(mask),passed=[];let c=0;
 for(const v of V)for(let t=v;t+P.at(-1)<=X;t+=B)if(t>127&&A.every((a,i)=>a[t%check[i]])){
  c++;if(P.every(d=>base2(t+d)))passed.push(t);
 }
 counts.push({r,starts:V.length,through127:c,passed,small});
}
return counts;
}
const verification=finite(keep[6][1]);
if(verification.reduce((s,x)=>s+x.through127,0)!==4349||verification.some(x=>x.passed.length||x.small.length))throw Error("finite exclusion");
const tiny=[];for(let x=3;x<=500;x+=2){let yes=true;for(let d=3;d*d<=x;d+=2)if(x%d===0){yes=false;break;}if(yes)tiny.push(x);}
for(let i=0;tiny[i]<=127;i++){
 const q=Array.from({length:24},(_,k)=>(tiny[i+k+1]-tiny[i+k])/2);
 if(q.every(g=>g<=6)&&q.filter(g=>g>4).length<=2&&apex(q.slice(0,23))>1&&apex(q.slice(1))>1)throw Error("short actual start");
}
console.log(verification);
```
