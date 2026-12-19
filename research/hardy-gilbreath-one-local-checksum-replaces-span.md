# A local checksum replaces the span in the width-seven independent-fault decoder

In the [cap-14 width-seven model](https://github.com/eliottcassidy2000/math/blob/576d164e3cf0ab40f58ab45812b4e1484600aba9/research/hardy-gilbreath-width-seven-wrong-sign-first-third-bit.md), trust parity, allow one wrong ternary sign and one independent wrong fresh second bit. The upper two bit planes alone cannot repair both ([actual example](https://github.com/eliottcassidy2000/math/blob/77893bd9e7fe8aeaefd9d6ec604aaaa99bc41ccc/research/gilbreath-width-seven-full-upper-planes-one-lie-impossible.md)). Here one **trusted local checksum bit** substitutes for a span residue. Take the first child \(x=|g_1-g_0|\) of the half-gap row and report `bit_1(x) XOR bit_2(x)` (zero-based bits), equivalently whether \(2\le x\le5\).

This is the **unique** XOR of at most two coordinates from the two upper planes that permits correction of the independent faults using fresh second bits. No raw bit works. Of the 983 unlike-first-hit pairs within sign radius two, 333 have second-bit distance at most two. Their 12 distinct two-plane difference masks each impose one odd dot product on the checksum. Enumerating the 56 column signatures and their pairwise XORs gives the unique support, 7 and 35 in the concatenated row-major planes. This is a checksum computed and trusted at the source, not one raw probe.

After the checksum and noisy signs, **five fresh second-bit reads** suffice and are necessary in the worst case, even with feedback. For all but two mixed reports, at least three second-bit coordinates each separate every unlike-hit pair, so read any three. In both exceptional reports the same five-coordinate bank works: row-major indices represented by mask 67113027.

For the lower bound, actual starts **338263, 44549339, 5587499** share a noisy report and trusted checksum but give labels 2, never, 6. Four binary reads cannot identify three hypotheses with one lie even with feedback: after the first question answer the value shared by at least two hypotheses. If the split is 2–1, with three questions left the two honest hypotheses each require four distinct transcripts and the already-lied hypothesis needs another, exceeding eight. If the split is 3–0, at least twelve transcripts are needed. The local one-bit checksum gives five fresh bits worst-case; [trusted span mod 5](https://github.com/eliottcassidy2000/math/blob/5e2e497cbd02f3900a3875a0412154dde26a4404/research/gilbreath-wrong-sign-span-mod5-mod7-fresh-faults.md) gives three. A local tag is not a function only of span, so this does not contradict the [four-symbol span-only lower bound](https://github.com/eliottcassidy2000/math/blob/2786a3e7a8b08dffb4f443e474dcb9359bf8bc19/research/gilbreath-width-seven-four-tag-wrong-sign-and-fresh-lie.md).

To replay, take the radius-one enumeration in the first linked note through creation of `pairs`, just before `function third`, then append the following. Trial division verifies every marked and intervening site of the three actual windows.

```js
function T(w){let r=0,j=0;while(w.length){for(const x of w)r|=(x>>2&1)<<j++;w=w.slice(1).map((x,i)=>Math.abs(x-w[i]));}return r;}
function pc(n){return n.toString(2).replaceAll("0","").length;}
function pin(w){const x=Math.abs(w[1]-w[0]);return ((x>>1)^(x>>2))&1;}
const B=[...pairs.values()].filter(x=>x.d<=2);
const D=[...new Set(B.map(({u,v})=>BigInt(u.b^v.b)|(BigInt(T(u.w)^T(v.w))<<28n)))];
const col=Array.from({length:56},(_,i)=>D.reduce((r,z,j)=>r|(Number(z>>BigInt(i)&1n)<<j),0));
const target=(1<<D.length)-1;
let short=0,twos=[];
for(let i=0;i<56;i++){if(col[i]===target)short++;for(let j=i+1;j<56;j++)if((col[i]^col[j])===target)twos.push([i,j]);}
if(B.length!==333||D.length!==12||short||JSON.stringify(twos)!=="[[7,35]]")throw Error("checksum");
let exceptions=0, mixed=0;
for(const g of H.values())for(const c of [0,1]){
 const q=g.filter(x=>pin(x.w)===c), ds=[];
 for(let i=0;i<q.length;i++)for(let j=i+1;j<q.length;j++)if(q[i].c!==q[j].c)ds.push(q[i].b^q[j].b);
 if(!ds.length)continue;mixed++;
 if(pc(ds.reduce((a,b)=>a&b))>=3)continue;
 if(ds.some(d=>pc(d&67113027)<3))throw Error("exception");
 exceptions++;
}
if(exceptions!==2||mixed!==1844)throw Error("budget");
function prime(n){if(n<2)return false;for(let j=2;j*j<=n;j++)if(n%j===0)return false;return true;}
const word=[[338263,[2,1,5,4,3,2,6]],[44549339,[4,3,5,4,3,2,4]],[5587499,[4,3,5,4,3,2,6]]];
const labels=new Set();
for(const [start,w] of word){
 let p=start;if(!prime(p))throw Error("start");
 for(const g of w){for(let j=1;j<2*g;j++)if(prime(p+j))throw Error("interloper");p+=2*g;if(!prime(p))throw Error("endpoint");}
 const [t,_,a]=measure(w);labels.add(a);const [pp,ss]=t.split("/");
 if(pin(w)!==0||pp!=="0110100.101110.11001.0101.111.00.0"||[...ss.replaceAll(".","")].filter((x,i)=>x!=="020002201121012202121"[i]).length>1)throw Error("report");
}
if([...labels].sort((a,b)=>a-b).join(",")!=="-1,2,6")throw Error("three labels");
```

Finite readout only: this does not certify the prime-2 wall.
