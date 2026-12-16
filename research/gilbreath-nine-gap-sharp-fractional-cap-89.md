# The nine-gap shift-15 fractional divisor cutoff is exactly 89

For the [shift-15 nine-gap packet](https://github.com/eliottcassidy2000/math/blob/dad8e01b10abe865db350a5140a1d438d9b91613/research/gilbreath-shift-fifteen-nine-gap-crt-cap-bracket.md), the fractional divisor cap is exactly **89**. The earlier cap-83 dual has 5,183 units of required weight versus at most 5,181 units supplied. The new primal below spends at most 4,200 integer tickets in each prime bucket through 89 and supplies at least 4,200 at all 161 interior even offsets. The odd offsets clear by parity. Since 89 immediately follows 83, these two certificates pin the fractional threshold.

A single CRT start, in contrast, needs divisors through at least **103**. The same integer dual weights give a short exhaustive search excluding cap 101 in 2,562 nodes, independently agreeing with the [separate cap-101 exclusion](https://github.com/eliottcassidy2000/math/blob/f808a60c4d4bc3c51b057b7a5bf6691a2244c6e5/research/weil-gilbreath-shift-fifteen-integral-cover-cap-at-least-103.md). At each node the still-uncovered weight supplies a lower bound on what remains, and the sum of individual prime maxima supplies an upper bound. Remove choices whose loss from their prime-wise maximum exceeds the slack. Branch on a prime with the fewest viable choices; if any uncovered position has no candidate, prune. Ignoring empty residues is safe because any legal nonempty replacement yields a weakly larger union. This certifies a minimum gap of three prime steps between the fractional and integer cutoffs. The cap-109 actual CRT class from the earlier work remains an upper bound, not a claim of ten consecutive primes.

```js
const E=[0,30,64,108,154,184,250,280,310,340],P=[3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101];
const X=Array.from({length:169},(_,i)=>2*i+2).filter(x=>!E.includes(x));
const w=[0,52,0,0,45,27,1,29,53,0,35,55,0,54,0,1,9,5,51,23,0,49,2,2,55,70,0,22,67,0,33,5,54,66,8,1,72,4,49,41,0,55,33,0,62,49,16,42,59,0,54,0,44,82,0,13,80,0,84,79,6,70,1,2,32,82,6,40,100,0,73,92,0,84,3,1,39,9,44,98,6,51,6,0,72,80,0,92,0,70,54,3,30,98,2,0,94,0,86,86,0,60,0,4,59,96,0,20,94,0,20,100,0,62,86,0,5,63,0,46,4,20,25,15,44,84,0,51,70,0,48,49,1,11,2,0,75,0,18,55,0,41,4,0,47,73,2,48,0,24,86,1,16,80,0,2,36,0,20,9,3],votes=[[3,2,4200],[5,1,1962],[5,2,2238],[7,6,4200],[11,1,953],[11,3,839],[11,4,1179],[11,6,1209],[11,7,20],[13,1,434],[13,5,1059],[13,6,1126],[13,8,351],[13,9,410],[13,10,820],[17,2,427],[17,3,79],[17,5,2],[17,7,555],[17,9,842],[17,10,1619],[17,11,19],[17,16,657],[19,1,1103],[19,4,17],[19,5,919],[19,8,765],[19,9,1026],[19,10,2],[19,12,10],[19,15,5],[19,16,241],[19,18,112],[23,1,3],[23,2,325],[23,5,16],[23,6,8],[23,8,1143],[23,10,924],[23,12,1022],[23,14,6],[23,15,370],[23,19,383],[29,2,1],[29,4,2507],[29,5,1318],[29,7,4],[29,8,10],[29,11,9],[29,14,4],[29,22,2],[29,24,7],[29,28,338],[31,4,1],[31,12,8],[31,14,10],[31,18,2],[31,20,1460],[31,22,1081],[31,23,1181],[31,24,447],[31,26,9],[31,28,1],[37,1,2],[37,3,684],[37,4,1],[37,5,609],[37,8,35],[37,9,2],[37,10,214],[37,12,1],[37,13,262],[37,15,14],[37,16,25],[37,18,477],[37,19,261],[37,20,255],[37,22,78],[37,24,430],[37,29,527],[37,33,1],[37,35,322],[41,1,1003],[41,2,3],[41,5,7],[41,6,4],[41,8,2],[41,10,2],[41,17,18],[41,18,825],[41,19,983],[41,22,143],[41,24,1016],[41,28,14],[41,29,180],[43,1,1],[43,3,2],[43,5,2],[43,11,6],[43,17,515],[43,18,1317],[43,19,945],[43,23,268],[43,34,1],[43,36,8],[43,38,1128],[43,40,4],[43,42,3],[47,1,1],[47,3,207],[47,5,5],[47,6,1],[47,7,6],[47,10,1],[47,12,1],[47,16,672],[47,20,1461],[47,22,278],[47,36,1535],[47,40,26],[47,46,6],[53,4,1],[53,6,2],[53,8,61],[53,9,1797],[53,10,644],[53,14,2],[53,16,681],[53,18,404],[53,19,27],[53,28,33],[53,41,193],[53,49,203],[53,52,152],[59,1,1],[59,2,802],[59,9,279],[59,11,47],[59,13,159],[59,21,13],[59,23,225],[59,24,3],[59,26,748],[59,28,390],[59,32,712],[59,38,766],[59,40,2],[59,43,1],[59,52,50],[59,54,1],[59,58,1],[61,2,525],[61,7,8],[61,13,2],[61,16,1],[61,17,1],[61,18,2],[61,20,3],[61,21,270],[61,25,1],[61,26,29],[61,27,236],[61,28,901],[61,39,5],[61,40,1],[61,45,1191],[61,46,994],[61,51,29],[61,54,1],[67,1,1],[67,3,854],[67,8,1],[67,10,5],[67,14,2],[67,16,7],[67,21,492],[67,27,1268],[67,33,4],[67,34,1],[67,38,1],[67,44,1],[67,52,205],[67,56,7],[67,63,1351],[71,1,18],[71,2,1],[71,4,515],[71,7,1635],[71,8,2],[71,14,891],[71,22,8],[71,24,10],[71,28,1],[71,36,1],[71,38,1],[71,40,1088],[71,49,3],[71,54,11],[71,55,4],[71,66,11],[73,2,4],[73,4,1],[73,10,1],[73,12,1],[73,15,2194],[73,16,1],[73,21,17],[73,24,3],[73,32,87],[73,40,344],[73,46,1],[73,51,39],[73,52,1507],[79,2,1],[79,4,5],[79,8,2],[79,10,5],[79,14,3],[79,18,1],[79,22,4],[79,27,34],[79,28,281],[79,40,1613],[79,46,493],[79,51,434],[79,52,47],[79,69,798],[79,70,479],[83,2,67],[83,4,6],[83,6,1],[83,19,12],[83,24,833],[83,42,13],[83,54,1546],[83,55,1276],[83,67,210],[83,68,1],[83,72,235],[89,1,1],[89,7,9],[89,12,3],[89,25,2],[89,26,29],[89,31,875],[89,37,1252],[89,42,1],[89,49,12],[89,54,1],[89,55,46],[89,60,1523],[89,67,442],[89,78,3],[89,79,1]];
const sum=a=>a.reduce((s,x)=>s+x,0),ok=x=>{if(!x)throw Error("certificate")};
ok(X.length===161 && w.length===X.length && sum(w)===5183);
const Q=P.filter(p=>p<=89);
ok(votes.every(([p,r,n])=>Q.includes(p)&&r>=0&&r<p&&Number.isInteger(r)&&Number.isInteger(n)&&n>=0&&E.every(x=>x%p!==r)));
ok(Q.every(p=>sum(votes.filter(t=>t[0]===p).map(t=>t[2]))<=4200));
ok(X.every(x=>sum(votes.filter(([p,r])=>x%p===r).map(t=>t[2]))>=4200));
let d=0;for(const p of P.filter(p=>p<=83)){
 let m=0;for(let r=0;r<p;r++)if(E.every(x=>x%p!==r))m=Math.max(m,sum(X.map((x,i)=>x%p===r?w[i]:0)));
 d+=m;
}
ok(d===5181);
const integral=(cap,w,budget,grid)=>{
const {P,E,X}=grid, B=P.slice(0,P.indexOf(cap)+1).map(p=>Array.from({length:p},(_,r)=>({r,a:X.flatMap((x,i)=>x%p===r?[i]:[])})).filter(({r,a})=>a.length&&E.every(x=>x%p!==r)));
const d=new Uint8Array(X.length), S=B.map(()=>-1);let nodes=0,stopped=false;
function go(T,mask,u){
if(u===0)return true;if(++nodes>budget){stopped=true;return false}
let mm=0,V=[],counts=new Uint8Array(X.length);
for(let j=0;j<B.length;j++)if(mask&(1<<j)){let L=B[j].map(({a},k)=>[a.reduce((s,i)=>s+(!d[i]?w[i]:0),0),k]).sort((a,b)=>b[0]-a[0]);mm+=L[0][0];V.push([j,L]);}
if(mm<T||!mask)return false;
let slack=mm-T,C=[],jj=-1,n=1e9;
for(let [j,L] of V){let opts=L.filter(([s])=>L[0][0]-s<=slack);if(opts.length<n){C=opts;jj=j;n=opts.length}
for(let [,k] of opts)for(let i of B[j][k].a)counts[i]++;}
if(counts.some((c,i)=>!d[i]&&!c))return false;
for(let [s,k] of C){let a=B[jj][k].a,n=a.reduce((t,i)=>t+(!d[i]),0);for(let i of a)d[i]++;S[jj]=B[jj][k].r;
if(go(T-s,mask^(1<<jj),u-n))return true;if(stopped)return false;for(let i of a)d[i]--;S[jj]=-1;}return false;}
let yes=go(w.reduce((a,b)=>a+b,0),(1<<B.length)-1,X.length);
return {cap,yes,stopped,nodes,S};};
const z=integral(101,w,300000,{P,E,X});
ok(!z.yes&&!z.stopped&&z.nodes===2562);
```
