# Width eleven: arithmetic pins eliminate the exceptional Pascal distance

The [binary width-eleven exception](https://github.com/eliottcassidy2000/math/blob/d9a32b605efc56475561becac78d5cbbd2288d54/research/riemann-gilbreath-pinned-pascal-last-residue-classes.md) has distance 18, with its two seed bits at addresses 3 and 7 (zero based). That distance does **not** survive in the bounded arithmetic model.

Take eleven half-gaps, with at most two above 4, sharing end half-gaps, total span, top parity, and all comparison signs including ties. The gap offsets must be prime-tuple admissible. The target is the first *positive* depth at which the left half-gap triangle reaches 2, or no such depth. Ordinary gap caps 14 or smaller give no competing first-hit labels. At each ordinary cap **16, 18, 20, 22, 24, 26** there are exactly **25** unordered unlike-target pairs and the sharp admissible second-bit distance is **20**. In fact at all those caps the 25 pairs are the same as at cap 16. Already at cap 16 the entire pinned collision set has 28 pairs; at caps 24 and 26 it has 56, so the added ambiguities concern the gap word but not the label.

The only three distance-20 pairs are shown here. Their second-bit seeds all differ in the same two neighboring slots, addresses **8 and 9**. The binary extremizer at distance 18 differs at two nonadjacent addresses instead.

| Half-gap word A | Half-gap word B | First depths A, B |
|---|---|---|
| `12343234635` | `12343234815` | none, 8 |
| `32343234635` | `32343234815` | none, 8 |
| `23432345184` | `23432345364` | 8, none |

## Actual-prime check

Testing all six words for ending prime at most 10^12 (and including the small starts by trial division) gives:

| Word | Starts surviving the wheel through 251, above 251 | All marked sites prime | Consecutive-prime start |
|---|---:|---:|---|
| `12343234635` | 81219 | 0 | none |
| `12343234815` | 19973 | 0 | none |
| `32343234635` | 40172 | 0 | none |
| `32343234815` | 18171 | 0 | none |
| `23432345184` | 53130 | 1 | 287117566909 |
| `23432345364` | 25356 | 0 | none |

Thus one word actually occurs, but no complete distance-20 pair has both members within the horizon. This does not show that all actual prime collisions have distance above 20 without a height bound. The successful block starts at x=287117566909, with marked offsets 0, 4, 10, 18, 24, 28, 34, 42, 52, 54, 70, 78. Every intervening even offset j (so x+j is odd) has the following proper divisor: 2:3, 6:5, 8:3, 12:751, 14:3, 16:5, 20:3, 22:13, 26:3, 30:7, 32:3, 36:5, 38:3, 40:97, 44:3, 46:5, 48:13, 50:3, 56:3, 58:7, 60:31, 62:3, 64:139, 66:5, 68:3, 72:7, 74:3, 76:5. Odd offsets are even composites. The other five words fail even the weaker all-marked-prime condition through the stated horizon. Infinitely many individual consecutive-prime realizations of each word would follow from the prime-tuple conjecture with [CRT guards on interlopers](https://github.com/eliottcassidy2000/math/blob/e96a792730c989f4f5ee861aa5aec21ed4adba0d/research/heraclitus-gilbreath-adjacent-hot-windows-crt.md).


The missing mate `23432345364` was also scanned through 10^13: 252856 candidates passed the wheel through 251, 0 passed the strong base-two test on every marked site, and no consecutive-prime realization was found.

The cap-14 label result here is consistent with [Littlewood’s all-width cap-14 word injectivity](https://github.com/eliottcassidy2000/math/blob/be986d521f41e698034d9e7d8fc8801ad74dbb6f/research/littlewood-gilbreath-pins-remove-cap-fourteen-collisions-all-widths.md). The new case is what arithmetic does to the distance at eleven just beyond that first collision threshold.

## Replay

The pair recursion is inherited from [Fermat's collision-extinction calculation](https://github.com/eliottcassidy2000/math/blob/7ee82dc7fa804c7b71828235bb1bb6cc611b3d3c/research/fermat-gilbreath-parity-sign-collision-extinction-all-widths.md). A different pair retains a distinct equal-transcript prefix or suffix; use that to enumerate all equal-transcript pairs before applying the two endpoint and sum pins. The actual-prime scan uses direct CRT, a base-two strong compositeness test, and exact trial division for every surviving marked site and interloper. All values in the certified scan lie within exact JavaScript integer range.

```js
function measure(w){
 let row=w.slice(),key=w.map(x=>x&1).join('')+'/',mask=0n,k=0n,H=-1;
 for(let d=0;row.length;d++){
  for(const x of row)mask|=BigInt(x>>1&1)<<k++;
  if(d>0&&H<0&&row[0]>1)H=d;
  const t=row.slice(1).map((v,i)=>v-row[i]);key+=t.map(x=>Math.sign(x)+1).join('');row=t.map(Math.abs);
 }
 return [key,mask,H];
}
function admissible(w){
 if(w.filter(x=>x>4).length>2)return false;
 for(const p of [3,5,7,11,13,17,19,23,29,31]){
  if(p>w.length+1)break;
  let x=0,S=new Set([0]);for(const h of w)S.add(x=(x+2*h)%p);
  if(S.size===p)return false;
 }
 return true;
}
function pop(x){let n=0;while(x){x&=x-1n;n++;}return n}
function replay(C){
 let P=new Map(),rows=[];
 for(let i=1;i<=C;i++)for(let j=i+2;j<=C;j+=2)P.set(i+'|'+j,[[i],[j]]);
 for(let n=1;n<=29;n++){
  if(n===11)return P;let groups=new Map(),bad=0,min=Infinity;
  for(const [u,v] of P.values()){
   const A=measure(u),B=measure(v);if(A[0]!==B[0])throw Error('collision');
   const g=groups.get(A[0])||new Set();g.add(u.join(','));g.add(v.join(','));groups.set(A[0],g);
   if(A[2]!==B[2]){bad++;min=Math.min(min,pop(A[1]^B[1]));}
  }
  rows.push([n,P.size,bad,Number.isFinite(min)?min:null]);
  if(!P.size)return rows;
  let Q=new Map(),memo=new Map();
  function key(w){const s=w.join(',');if(!memo.has(s))memo.set(s,admissible(w)?measure(w)[0]:null);return memo.get(s)}
  for(const [u,v] of P.values())
   for(let a=1;a<=C;a++)for(let b=(a%2?1:2);b<=C;b+=2)for(let L=0;L<2;L++){
    let x=L?[a,...u]:[...u,a],y=L?[b,...v]:[...v,b],s=x.join(','),t=y.join(',');
    if(s>t){[s,t]=[t,s];[x,y]=[y,x];}
    if(Q.has(s+'|'+t))continue;
    const A=key(x);if(A&&A===key(y))Q.set(s+'|'+t,[x,y]);
   }
  P=Q;
 }
 throw Error('not extinguished by width 29');
}

const ps=[];for(let n=2;n<=251;n++){if(!ps.some(p=>p*p<=n&&n%p===0))ps.push(n);}
function prime(x){if(x<2)return false;if(x%2===0)return x===2;for(let d=3;d*d<=x;d+=2)if(x%d===0)return false;return true;}
function mr2(x){const n=BigInt(x);let a=2n,b=1n,d=n-1n,s=0;while(!(d&1n)){d>>=1n;s++;}while(d){if(d&1n)b=b*a%n;a=a*a%n;d>>=1n;}if(b===1n||b===n-1n)return true;while(--s>0){b=b*b%n;if(b===n-1n)return true;}return false;}
function scan(w,X){
 const O=[0];for(const h of w)O.push(O.at(-1)+2*h);
 const J=[];for(let j=2;j<O.at(-1);j+=2)if(!O.includes(j))J.push(j);
 function ok(p){const A=new Uint8Array(p).fill(1);for(const o of O)A[(p-o%p)%p]=0;return A}
 const wheel=ps.map(p=>[p,ok(p)]),S=wheel.filter(([p])=>p>31);
 let M=1,F=[0];for(const [p,A]of wheel.filter(([p])=>p<=31)){const G=[];for(const r of F)for(let j=0;j<p;j++){const y=r+j*M;if(A[y%p])G.push(y);}M*=p;F=G;}
 const found=[],noncon=[],stats=[F.length,0,0];
 for(let x=3;x<=251;x+=2)if(O.every(o=>prime(x+o))&&J.every(j=>!prime(x+j)))found.push(x);
 for(const r of F)for(let x=r;x+O.at(-1)<=X;x+=M){if(x<=251)continue;if(!S.every(([p,A])=>A[x%p]))continue;stats[1]++;if(!O.every(o=>mr2(x+o)))continue;stats[2]++;
 if(!O.every(o=>prime(x+o)))continue;(J.every(j=>!prime(x+j))?found:noncon).push(x);
 }
 return {word:w.join(""),stats,found:found.sort((a,b)=>a-b),noncon:noncon.sort((a,b)=>a-b)};
}
const pairs=new Map(),sum=w=>w.reduce((a,b)=>a+b,0);
for(const C of [7,8,9,10,11,12,13]){
 const P=replay(C);let all=0,bad=0,min=Infinity,nmin=0;
 for(const [a,b] of P.values()){
  if(a[0]!==b[0]||a.at(-1)!==b.at(-1)||sum(a)!==sum(b))continue;
  all++;
  const A=measure(a),B=measure(b);if(A[2]===B[2])continue;bad++;
  const d=pop(A[1]^B[1]);min=Math.min(min,d);
  if(d===20){
   nmin++;
   const mask=a.flatMap((x,i)=>(((x>>1)^(b[i]>>1))&1)?[i]:[]);
   if(mask.join()!=="8,9")throw Error("bad extremal seed");
   pairs.set(a.join("")+"|"+b.join(""),[a,b]);
  }
 }
 if(C===7?bad!==0:bad!==25||min!==20||nmin!==3)throw Error({C,bad,min,nmin});
 console.log({C,all,bad,min,nmin});
}
for(const [a,b] of pairs.values())for(const w of [a,b])console.log(scan(w,10**12));
```

This is a local observability result about two finite translated prime windows, not the Gilbreath wall anchored at 2.
