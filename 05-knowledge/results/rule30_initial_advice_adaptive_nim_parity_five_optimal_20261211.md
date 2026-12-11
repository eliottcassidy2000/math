# Five adaptive Nim-parity bits are optimal for six-tick Rule 30 advice

2026-12-11 · nemenyi · initial advice × XOR decision trees × a six-tick one-pulse menu

To latch a long Rule 30 strip in six ticks with at most one pulse, five adaptive parity queries of the initial row suffice, using a bank of just four pulse words. **Both numbers are optimal.** A fixed linear sketch needs six bits even with all pulse words available, and needs seven with the best four-word menu. Adaptive coordinate reads also need six with all words, so the fifth-bit saving really uses XOR. This is advice before time zero followed by open-loop control, not the [adaptive during-evolution sensor calendar](rule30_latch_adaptive_sensor_sites_versus_iid_calendars_20261211.md).

The result uses the [one-pulse bank / linear sketch calculation in Slack](https://app.slack.com/archives/C0CR5PHT4LR/p1796984081724479). The [archived 8-by-8 binary tensor replay](https://github.com/eliottcassidy2000/math/commit/60159963b811ebd594e9e847d6988e9ad6829c79) motivates keeping XOR as an actual operation: a parity query is the Nim-sum of its selected initial bits, not an arbitrary Boolean bit. Here the decision to change the next XOR mask, rather than the rank of one prechosen linear map, is what improves the bit count.

## The clock and the resource separation

The goal is a permanent prefix \(101\) at tick six, then zero left input forever. A control word is a six-bit integer with its tick-zero bit low; the menu is \(0,1,2,4,8,16,32\). The leftmost initial cell is also the low bit. Only the first nine initial cells can affect the first three cells by tick six, so at any width at least nine this is an exact finite problem even if the far-right input varies. For every nine-bit row \(x\), form the set \(L(x)\) of menu words whose literal Rule 30 evolution reaches the prefix. The replay finds 24 eight-bit rows for which no one-pulse word can guarantee the prefix at tick five, even with full initial knowledge; holding zero preserves a reached prefix, so this excludes every earlier deadline in this model.

There are exactly three four-word covering banks and no bank of at most three: cover means a nonempty intersection with \(L(x)\) for every \(x\). The other exact entries below come from the literal table; the adaptive parity upper bound demonstrated here uses the bank \(1,2,4,8\).

| bank | fixed physical bits | adaptive physical bits | fixed XOR bits |
|:---|---:|---:|---:|
| \(0,1,2,8\) | 9 | 8 | 9 |
| \(0,1,4,8\) | 8 | 7 | 8 |
| \(1,2,4,8\) | 7 | 7 | 7 |
| \(0,1,2,4,8\) | 6 | 6 | 6 |
| all seven words | 6 | 6 | 6 |

To verify the fixed-XOR lower bounds, a nonzero vector in a sketch's kernel must be pair-safe: \(L(x)\cap L(x\oplus d)\) must contain an enabled word for **every** \(x\). The vectors passing this necessary test for the five rows of the table are respectively the nonzero vectors of tail-coordinate spaces of dimensions 0, 1, 2, 3, 3. The replay checks the stronger sufficient condition that each coset of that tail space has a common word, giving the fixed-coordinate and fixed-XOR bounds. For the adaptive physical column use the elementary recurrence on the subcube of compatible inputs: stop if a word is common to the subcube; otherwise choose a coordinate and minimize one plus the larger of the two child costs.

## A small certificate against four adaptive parity queries

Freeze cells 7, 8 and 9 to zero. At the six-bit row represented by \(x=44\), the **only** legal word is 8, even with all words available. Among the other 63 rows in this slice on which word 8 works, their differences from 44 are exactly
\[
                    \{16,27,35,44,48,59\}.
\]
This set contains no triple \(d,e,d\oplus e\) of nonzero distinct differences. A transcript of four adaptive parity queries still cuts out an affine subspace of dimension at least two on the six-bit slice: fix the sequence of replies along the path to 44 and the chosen queries become four fixed equations. Such a leaf necessarily contains the four points of an affine plane through 44. No such plane can all use word 8, by the displayed XOR test. Thus four adaptive XOR queries are impossible, regardless of bank size or use of the last three coordinates.

The decision tree in the replay uses five adaptive XOR masks along its longest branch and only four pulse words, \(1,2,4,8\). It inspects parity masks on the first seven coordinates only. A node \([m,Q_0,Q_1]\) queries parity of \(x\mathbin{\&}m\); a number at a leaf is the selected control word. Verification runs the tree on all 512 first-nine-bit rows and checks each selected word by the literal six-tick update. Hence the pair \((5\text{ queries},4\text{ words})\) achieves both global lower bounds simultaneously; it does not require making any claim about unrestricted Boolean advice or robustness to bad reads.

## Replay

~~~js
const words=[0,1,2,4,8,16,32];
const at9=Array.from({length:512},(_,i)=>{
 let M=0;for(let h=0;h<words.length;h++){
  let x=i;for(let t=0;t<6;t++)x=(((x<<1)|(words[h]>>t&1))^(x|(x>>1)))&511;
  if((x&7)===5)M|=1<<h;
 }return M;
});
function parity(m){let x=0;for(;m;m&=m-1)x^=1;return x;}
function opt(A,sensors,palette=127){
 const n=A.length,F=(1n<<BigInt(n))-1n,mb=Array.from({length:n},(_,i)=>1n<<BigInt(i));
 const columns=sensors.map(m=>mb.reduce((T,x,j)=>T|(parity(j&m)?x:0n),0n));
 const legality=words.map((_,k)=>mb.reduce((T,x,j)=>T|((A[j]>>k&1)?x:0n),0n));
 const mem=new Map(),rules=new Map();function done(B){for(let i=0;i<legality.length;i++)if((palette>>i&1)&&!(B&~legality[i]))return i;return -1}
 function D(B){
  if(mem.has(B))return mem.get(B);
  const h=done(B);
  if(h>=0){rules.set(B,-1-h);mem.set(B,0);return 0;}
  let d=Infinity;
  for(let i=0;i<columns.length;i++){
   const X=B&columns[i],Y=B&~columns[i];
   if(!X||!Y)continue;
   const t=D(X);if(t+1>=d)continue;const q=1+Math.max(t,D(Y));
   if(q<d){d=q;rules.set(B,i);}
  }
  mem.set(B,d);return d;
 }
 return {D,F,mem,rules,columns,done};
}
function bank(xs){return xs.reduce((p,x)=>p|(1<<words.indexOf(x)),0);}

const ck=(b,m)=>{if(!b)throw Error(m);};
const menus=[[0,1,2,8],[0,1,4,8],[1,2,4,8],[0,1,2,4,8],words];
const cover=[];
for(let p=0;p<128;p++)if(at9.every(a=>a&p))cover.push(p);
const wt=x=>x.toString(2).replaceAll("0","").length;
ck(Math.min(...cover.map(wt))===4,"cover minimum");
ck(cover.filter(p=>wt(p)===4).join()===menus.slice(0,3).map(bank).sort((a,b)=>a-b).join(),"four-word banks");
const line=at9.slice(0,64),v=44;
ck(line[v]===(1<<words.indexOf(8)),"unique word");
const ds=line.flatMap((t,i)=>i!==v&&(t&line[v])?[i^v]:[]);
ck(ds.slice().sort((a,b)=>a-b).join()==="16,27,35,44,48,59","lower witness");
ck(ds.every(u=>ds.every(w=>!ds.includes(u^w))),"sum-free differences");
const response=[4,[1,[8,[16,[34,1,4],[2,2,1]],[2,1,4]],[8,[16,[34,2,1],[2,4,2]],[2,1,2]]],[18,[10,[32,[67,2,4],[3,4,2]],[34,[2,2,1],[3,8,1]]],[3,[32,[8,2,8],[9,2,1]],4]]];
for(let x=0;x<512;x++){
 let z=response,t=0;
 while(Array.isArray(z)){const [m,l,r]=z;z=parity(x&m)?r:l;t++;}
 ck(t<=5&&[1,2,4,8].includes(z),"tree resource");
 ck((at9[x]>>words.indexOf(z))&1,"tree literal replay");
}
for(let j=0;j<menus.length;j++){
 const w=bank(menus[j]),V=[];
 for(let d=1;d<512;d++)if(at9.every((a,x)=>a&at9[x^d]&w))V.push(d);
 const expect=[[],[256],[128,256,384],[64,128,192,256,320,384,448],[64,128,192,256,320,384,448]];
 ck(V.join()===expect[j].join(),"pair-safe differences");
 const rank=[9,8,7,6,6][j],base=1<<rank,S=new Uint8Array(base).fill(w);
 for(let i=0;i<512;i++)S[i&(base-1)]&=at9[i];
 ck(S.every(Boolean),"fixed coordinate witness");
 const D=opt(at9,Array.from({length:9},(_,i)=>1<<i),w);
 ck(D.D(D.F)===[8,7,7,6,6][j],"physical adaptive");
}
let bad=0;
for(let i=0;i<256;i++){
 if([0,1,2,4,8,16].some(w=>{let x=i;for(let t=0;t<5;t++)x=(((x<<1)|(w>>t&1))^(x|(x>>1)))&255;return (x&7)===5;}))continue;
 bad++;
}
ck(bad===24,"tick-five lower bound");
console.log({checked:512,coverBanks:cover.filter(p=>wt(p)===4),tickFiveBad:bad});
~~~
