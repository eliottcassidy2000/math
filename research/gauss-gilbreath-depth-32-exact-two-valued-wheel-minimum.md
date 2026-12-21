# Depth 32: least larger gap and least span part company

Extend [Shannon's depth-eight and depth-sixteen wheel census](https://github.com/eliottcassidy2000/math/blob/43796b7c1c9dd7b17a61e1385c6970997b0b5587/research/shannon-gilbreath-two-valued-global-shortest-wheel-spans-at-eight-and-sixteen.md) to 33 gap positions (34 cumulative offsets). The exact **least span is 486**, uniquely using the pair **(6,24)**; 50 oriented words attain it. The exact **least larger gap is 18**, using **(12,18)**, whose best span is 492. Neither (6,12) nor (6,18) can produce a wheel-admissible hot word of this length.

Mod 3, if both gaps are nonzero they must alternate, giving identical endpoint letters at odd length, so no hot word. If only one gap is zero mod 3, at most one gap may be the other size. The repeatedly used gap then has a run of length at least 16 and must itself be divisible by 5 (already enough to make its span exceed 486 and its size exceed 18). Thus the only competing pairs for either minimum have both gaps divisible by six.

Scale the gaps to A<B by dividing by six. For the span cap 81, A≤2. Modulo five any consecutive run of A has at most three gaps (A is 1 or 2). If B occurs k times then 33−k≤3(k+1), so k≥8. It follows that A=1 permits B≤7, while A=2 permits only B=3. For the gap ceiling 18, the only scaled pairs are (1,2),(1,3),(2,3), which are each checked without a span restriction. The recursion below maintains the exact occupied residues for each prime through 31, and beyond 34 no wheel can fill. Endpoint inequality is the dyadic hot test.

Among the 50 span winners, adjacent swaps preserving heat and all wheels give **50 edges, ten components**: four of size 4, two of size 5, and four of size 6. The admissible start count modulo the primorial through 31 ranges from **36 to 420**. The best phase word, up to reversal, is `000111000101011011010100011100101` (0 means 6 and 1 means 24). The reversal closure is checked explicitly; an endpoint-aware span lower bound must not charge the required final long gap after the endpoint is already present. This is the same archive distinction as [Zeckendorf–Ferrers prefix precision](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/zeckendorf-ferrers-dyadic-width-precision-carry-aliases.md): a prefix restriction and a final width are different checks. As in the [toothpick tournament selector](https://github.com/eliottcassidy2000/math/blob/23ede89cee36f40d247bef029b79a26f4046fb3c/research/tournament-two-arc-selector-toothpick-contact-code.md), a swap changes one named interior offset, not the whole word. These are exact all-wheel statements, not consecutive-prime occurrences.

```js
function scan(A,B,N,cap){const ps=[5,7,11,13,17,19,23,29,31].filter(p=>p<=N+1),full=ps.map(p=>2**p-1),s=ps.map(()=>1);let nodes=0,min=cap,winners=[];function go(j,x,word){nodes++;if(x+(N-j)*A+(j<N&&(j===0||word[0]==="0")?B-A:0)>min)return;if(j===N){if(word[0]===word.at(-1))return;if(x<min){min=x;winners=[]}winners.push(word);return}
for(let b=0;b<2;b++){if(j===N-1&&String(b)===word[0])continue;const y=x+(b?B:A),old=[];let ok=true; for(let i=0;i<s.length;i++){const ss=s[i]|(1<<(y%ps[i]));if(ss===full[i]){ok=false;break}old.push(s[i]);s[i]=ss}if(ok)go(j+1,y,word+b);old.forEach((u,i)=>s[i]=u)}
}go(0,0,"");return [min,winners,nodes]}
const ps=[5,7,11,13,17,19,23,29,31], short=Array.from({length:6},(_,i)=>scan(1,i+2,33,81)), two=scan(2,3,33,81);
const words=short[2][1], rev=w=>[...w].reverse().join("");
if(short[2][0]!==81 || words.length!==50 || words.some(w=>!words.includes(rev(w))) || two[1].length ||
   short.some((r,i)=>i!==2&&r[1].length))throw Error("span");
const cap=[[1,2],[1,3],[2,3]].map(([a,b])=>scan(a,b,33,33*b));
if(cap[0][1].length||cap[1][1].length||cap[2][0]!==82||!cap[2][1].length)throw Error("gap");
let phases={};for(let w of words){let q=[0];for(let b of w)q.push(q.at(-1)+(b==="1"?4:1));
let v=ps.map(p=>p-new Set(q.map(x=>x%p)).size).reduce((a,b)=>a*b,2);
phases[v]=(phases[v]||0)+1;}
let g=words.map(()=>[]),edges=0;
for(let i=0;i<words.length;i++)for(let j=0;j<32;j++){let w=words[i];if(w[j]===w[j+1])continue;
const u=w.slice(0,j)+w[j+1]+w[j]+w.slice(j+2), k=words.indexOf(u);
if(k>i){g[i].push(k);g[k].push(i);edges++;}}
let seen=new Set(), comp=[];for(let i=0;i<words.length;i++)if(!seen.has(i)){
let q=[i];seen.add(i);for(let j=0;j<q.length;j++)for(let k of g[q[j]])if(!seen.has(k)){q.push(k);seen.add(k);}
comp.push(q.length);}
console.log({span:486,gap:18,words,phases,edges,comp});
```
