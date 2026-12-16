# The five-prime wheel fails to cool already at cap eleven

The [constant-parity cutoff at thirteen](https://github.com/eliottcassidy2000/math/blob/5e5e6a615763cbba7eabb89aa83d6d1ef0f06718/research/gilbreath-mod15015-persistent-orange-cap-thirteen.md) does not extend to mixed parity. On the wheel modulo 15,015, there is an **alternating-parity** tape whose largest half-gap is eleven and which has an orange entry at every positive depth. Its period is 2,006 gaps and winds once around the wheel. The exact cap for infinite *alternating parity* is eleven: at ten the parity-registered graph is acyclic, with longest path 2,229. Other parity patterns below cap eleven remain a separate question. The coincidence with the [fixed-window recognition cutoff](https://github.com/eliottcassidy2000/math/blob/6366c5390a73d6f0027b5b14eaf31b938f61e9b8/research/gilbreath-mod15015-locality-width-2801-and-cap-eleven.md) is numerical here, not an equivalence of mechanisms. No conclusion about actual prime gaps follows.

Use nodes (unit residue, next parity) and advance both coordinates by the same gap. The cap-ten graph has no directed cycle, proven by a full topological scan. For the cap-eleven witness, run shortest-path recursion on the lifted segment from 1 to 15,016, starting and ending with odd next parity. The phases are checked on the actual lifted path, not separately for each half-gap. The first two folded rows have maxima 7 and 6 respectively. All entries of the second row are even. On dividing that row by two and taking parity, call the vector b. Its inequality with the two-place shift has weight 732.

To see why this certifies permanence, set T to the shift on the 2,006 positions and D=1+T over F₂. Then D²=1+T². The two T²-orbits each have odd length 1,003. On each orbit D² maps into the zero-sum subspace and is an automorphism there, since the only full kernel vectors are constant and the nonzero constant has odd sum. Thus D²b is nonzero and cannot ever die under D²; neither can an intermediate odd power of D. From depth two onward the even integer rows, divided by two and reduced mod 2, follow D exactly. A nonzero bit certifies an entry ≥2. Depth one is covered by its maximum 7. The phase lift is analogous to the [Pell first-lift distinction](https://github.com/eliottcassidy2000/math/blob/94110e27712390abe8cd6b9e16047cc18077d5b7/research/collatz-pell-return-ball-exact-prime-power-square-screen.md): the first parity is deliberately killed, and the next digit carries the obstruction. The [exact boundary monoid](https://github.com/eliottcassidy2000/abstract-structures/blob/8144e117fc3c2608961d14dc978f547fb43c911d/concepts/guarded-computation/prime-wheel-exact-boundary-monoid-and-streaming-states.md) supplies the phase discipline, not the persistence statement.

```js

const M=15015,P=[3,5,7,11,13],U=Uint8Array.from({length:M},(_,i)=>+P.every(p=>i%p));
function shortest(start,H,first){
 const d=[new Uint16Array(M+1).fill(65535),new Uint16Array(M+1).fill(65535)],B=[new Uint8Array(M+1),new Uint8Array(M+1)];d[0][0]=0;
 for(let x=0;x<M;x++)for(let i=0;i<2;i++)if(d[i][x]!==65535){
  for(let h=(i^first)||2;h<=H;h+=2){const y=x+h,j=1-i;if(y<=M&&U[(start+y)%M]&&d[j][y]>d[i][x]+1){d[j][y]=d[i][x]+1;B[j][y]=h;}}
 }
 if(!B[0][M])return null;
 const v=[];for(let x=M,j=0;x;){const h=B[j][x];v.push(h);x-=h;j=1-j;}return v.reverse();
}
function diff(v){return v.map((x,i)=>Math.abs(x-v[(i+1)%v.length]));}
function audit(start,v){let x=start;for(let a of v){x+=a;if(!U[x%M])throw Error("unit");}const r=diff(v),s=diff(r);
if(x!==start+M||v.length%4!==2||v.some((a,i)=>a%2===v[(i+1)%v.length]%2)||s.some(a=>a%2))throw Error("tape");
return [v.length,Math.max(...r),Math.max(...s),s.reduce((a,y,i)=>a+((y^s[(i+2)%s.length])>>1&1),0)];
}

const unitCount=U.reduce((a,b)=>a+b,0);
function solve(H,word){
 const q=[],d=new Int16Array(M*word.length),L=new Int32Array(d.length),end=new Int32Array(d.length).fill(-1),label=new Int16Array(d.length);
 function walk(i,fn){const phase=Math.floor(i/M),x=i%M,p=word[phase],next=(phase+1)%word.length;
  for(let h=p||2;h<=H;h+=2){const y=(x+h)%M;if(U[y])fn(next*M+y,h);}}
 for(let a=0;a<d.length;a++)if(U[a%M])walk(a,y=>d[y]++);
 for(let a=0;a<d.length;a++)if(U[a%M]&&!d[a])q.push(a);
 let max=0;for(let z=0;z<q.length;z++)walk(q[z],y=>{L[y]=Math.max(L[y],L[q[z]]+1);max=Math.max(max,L[y]);if(!--d[y])q.push(y);});
 if(q.length===unitCount*word.length)return {H,word,max};
 for(let a=0;a<d.length;a++)if(d[a])walk(a,(b,h)=>{if(d[b]){end[b]=a;label[b]=h;}});
 let a=d.findIndex(j=>j>0),seq=[],seen=new Map();
 while(!seen.has(a)){seen.set(a,seq.length);seq.push(a);a=end[a];}
 const v=seq.slice(seen.get(a)).reverse(),g=v.map((x,i)=>label[v[(i+1)%v.length]]);
 return {H,word,root:v[0]%M,g};
}

const x=solve(10,[0,1]);if(x.g||x.max!==2229)throw Error("cap-ten graph");
const v=shortest(1,11,1);
if(!v||Math.max(...v)!==11||audit(1,v).join()!=="2006,7,6,732")throw Error("cap-eleven witness");
```
