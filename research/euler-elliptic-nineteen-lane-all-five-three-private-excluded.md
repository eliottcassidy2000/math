# Three private lanes are impossible in the all-five length-19 branch

Consider the (3,6,10) degree histogram from the [global XOR filter](https://github.com/eliottcassidy2000/math/blob/ebd931cf5b025270efe15b09f89a34444bd1d041/research/euler-elliptic-nineteen-lane-all-five-histograms.md). This is distinct from the [no-singleton exclusion](https://github.com/eliottcassidy2000/math/blob/1b75a0469595cfad578789cd2ac5296226d6348e/research/elliptic-nineteen-lane-all-five-no-singletons-excluded.md).

The six pair lanes and ten triple lanes spend 6+30=36 row pairs, exactly the pair budget. At any row, let s,e,t count its singleton, pair and triple incidences. Then s+e+t=5 and e+2t=8. Distinct lane masks imply s is zero or one. The three singleton rows therefore have (s,e,t)=(1,0,4) and the six other rows have (0,2,3).

Consequently the six pair lanes form a simple 2-regular graph on the six nonprivate rows. Up to renaming this graph is a six-cycle or two triangles. Its complement in K9 must decompose into ten triangles. The two exact covers have respectively 18 and 12 labeled fillings on the fixed pair graphs. Every filling violates even ambient distance five, before the named CM projections are read. Thus this histogram is excluded.

```js
const out=(()=>{

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const E=[];for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)E.push((1<<i)|(1<<j));
const out=[];
for(const parts of [[6],[3,3]]){
 const Q=[];let j=0;for(const a of parts){for(let i=0;i<a;i++)Q.push((1<<(j+i))|(1<<(j+(i+1)%a)));j+=a;}
 const left=E.filter(x=>!Q.includes(x)), S=[64,128,256];
 const tri=left.map(()=>[]);
 for(let i=0;i<9;i++)for(let j=i+1;j<9;j++)for(let k=j+1;k<9;k++){
 const ids=[[i,j],[i,k],[j,k]].map(([a,b])=>left.indexOf((1<<a)|(1<<b)));
 if(ids.includes(-1))continue;
 const m=ids.reduce((m,x)=>m|(1<<x),0),t=(1<<i)|(1<<j)|(1<<k);
 for(const a of ids)tri[a].push([m,t]);
 }
 let fills=0,d5=0,pass=0, bad={};
 function go(m,R){
 if(!m){
 fills++;
 const L=[...S,...Q,...R], W=Array.from({length:512},(_,i)=>L.reduce((s,v,j)=>s|((pc(i&v)%2)<<j),0));
 if(W.slice(1).some(x=>pc(x)<5))return;d5++;
 for(let i=0;i<9;i++)for(let x=1;x<512;x++)if(x!==1<<i&&pc(W[x]&~W[1<<i])<4){const w=pc(W[x]&~W[1<<i]);bad[w]=(bad[w]??0)+1;return;}
 pass++;return;
 }
 let C=null;
 for(let k=0;k<left.length;k++)if(m>>k&1){const A=tri[k].filter(([x])=>(x&m)===x);if(C===null||C.length>A.length)C=A;if(!C.length)return;}
 for(const [x,t] of C)go(m^x,[...R,t]);
 }
 go((1<<left.length)-1,[]);out.push({parts,fills,d5,pass,bad});
}
return out;
})();
if(JSON.stringify(out)!=='[{"parts":[6],"fills":18,"d5":0,"pass":0,"bad":{}},{"parts":[3,3],"fills":12,"d5":0,"pass":0,"bad":{}}]')throw Error("certificate");
console.log(out);
```

The enumeration branches on one remaining edge and tries every triangle containing it whose three edges remain, so it counts each filling once. This excludes one all-five histogram, not arbitrary length-19 banks.
