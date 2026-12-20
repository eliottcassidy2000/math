# Four erased lanes: the 23-lane profile with six weight-seven rows is impossible

In the [23-lane incidence reduction](https://github.com/eliottcassidy2000/math/blob/07c18b66ddec92c9f70a6585ac7e99b520805eec/research/elliptic-nine-cm-four-erasure-unrestricted-23-bound.md), assume exactly six of the nine CM rows weigh seven, and the other three weigh six. Equality forces nine pair lanes and fourteen triple lanes, all mixed and six-six intersections one, and all seven-seven intersections two.

At a six-row let e,t count pair and triple incidences: e+t=6 and e+2t=8, so e=4,t=2. At a seven-row the equations are e+t=7 and e+2t=13, so e=1,t=6. If a,b,c are the counts of pair lanes joining respectively two sixes, a six and seven, and two sevens, then 2a+b=12 and b+2c=6. Thus a-c=3, forcing a=3,c=0. Up to renaming, the pair graph is a triangle on the sixes, each joined to two private seven-neighbors.

The two triples through each six-row must pair the four seven-rows not joined to it in the pair graph. Each of the three has exactly three matchings to choose from. The eight remaining triples lie on the seven-rows alone and must fill the remaining pair multiplicities of a doubled K6. Lanes are distinct. The exact replay enumerates **45** completions on the fixed labeled pair graph; **32** pass ambient distance six, but every one of those has a named projection of minimum weight three instead of five. Consequently a 23-lane bank would need at least seven weight-seven rows.

```js
const r=(()=>{
const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const Q=[3,5,6,...Array.from({length:6},(_,i)=>(1<<Math.floor(i/2))|(1<<(i+3)))];
const T=[];for(let a=3;a<9;a++)for(let b=a+1;b<9;b++)for(let c=b+1;c<9;c++)T.push((1<<a)|(1<<b)|(1<<c));
const ed=[];for(let a=3;a<9;a++)for(let b=a+1;b<9;b++)ed.push((1<<a)|(1<<b));
const TE=T.map(x=>ed.map((e,j)=>(e&x)===e?j:-1).filter(j=>j>=0));
const seen=new Set();let total=0,ambient=0,ans=0;const counts={};
function finish(S){
 let mult=ed.map(e=>2-S.filter(x=>(x&e)===e).length);
 function go(R){
 let k=mult.findIndex(x=>x>0);if(k<0){
 if(new Set(R).size!==R.length)return;const key=S.join(",")+";"+R.slice().sort((a,b)=>a-b).join(",");if(seen.has(key))return;seen.add(key);
 total++;const L=[...Q,...S,...R],W=Array.from({length:512},(_,u)=>L.reduce((a,v,j)=>a|((pc(u&v)%2)<<j),0));
 if(W.slice(1).some(x=>pc(x)<6))return;ambient++;
 let z=9;for(let i=0;i<9;i++)for(let u=1;u<512;u++)if(u!==(1<<i))z=Math.min(z,pc(W[u]&~W[1<<i]));
 counts[z]=(counts[z]??0)+1;if(z>=5)ans++;return;
 }
 const A=TE.map((e,i)=>e.includes(k)&&e.every(j=>mult[j]>0)?i:-1).filter(i=>i>=0);
 for(const i of A){TE[i].forEach(j=>mult[j]--);go([...R,T[i]]);TE[i].forEach(j=>mult[j]++); // exclude reuse and permutations via canonical deduplication at leaves
 }
 }
 go([]);
}
const original=finish;
function pick(i,S){if(i===3){finish(S);return;}const a=Array.from({length:6},(_,j)=>j+3).filter(j=>Math.floor((j-3)/2)!==i);for(let j=1;j<4;j++){const A=(1<<i)|(1<<a[0])|(1<<a[j]),B=a.filter((_,k)=>k!==0&&k!==j).reduce((m,c)=>m|1<<c,1<<i);pick(i+1,[...S,A,B]);}}
pick(0,[]);return {total,ambient,ans,counts};
})();
if(JSON.stringify(r)!=='{"total":45,"ambient":32,"ans":0,"counts":{"3":32}}')throw Error("certificate");
console.log(r);
```

The recursion tries every compatible triple containing a remaining pair; repeated paths to the same labeled filling are deduplicated at the leaves. This excludes one weight profile only and is a finite lane-bank theorem, not a BSD inference.
