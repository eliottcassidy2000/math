# Two Collatz reset sources reach a sharp square-mark price of 533½

The [one-source refinement](https://github.com/eliottcassidy2000/math/blob/8a2a211fd446330cf52b3c0cc26f04cef25a277d/research/erdos-collatz-four-named-reset-classes-price-533.md) gives 25k+38h≥533m in the odd Collatz map. Here k counts odd steps, h counts halvings, and m counts edges whose endpoints sum to a square. The relaxed graph with two source refinements gives

    50k + 76h >= 1067m.

The new source is not guessed from the size of a number. Once the first source (2247) is refined further, the failed potential produces a different four-mark walk, with old slack 12, that uses a generic reset at lift 17402 (base state 2486, exponent 4, residue 1221 mod 1265). Its reset goes through the auxiliary to lift 11042 (base residue 312). None of the first four affordable word classes realizes that transfer mod 1265 and mod 7, even before the full square checks. This is an intermediate transport test in the sense of [Riemann’s 144/1440 analysis](https://github.com/eliottcassidy2000/math/blob/1cd10e1aa496a9b4f8d20d9c804c2226163467fe/research/riemann-collatz-144-1440-terminal-mixing.md), not an added terminal residue check.

Name all words costing less than 833 at source 2247 (six classes) and less than 820 at source 2486 (four classes). At both sources the leading exponent is 4, n≥24 and h≥g+3. These inequalities justify increasing each residual wildcard to its named threshold; ordinary and deferred-pair edges elsewhere are unmodified. The next four-mark obstruction is completely different:

    12572 -> 6993 -> 6195 -> 26558 -> 12572

It has three zero-slack edges and one edge of slack 14. No wildcard remains in this walk. It is sharp for the two-source relaxation, not an integer cycle. The corresponding base words are 4111123, 21123, 2127, and 6111. Testing their consecutive square marks with exact mod-7 transport gives no cyclic residue assignment.

The exact potential uses mark weight 7 and slack weight 2; its maximum is 126. The first 70 old slack levels account for 276,935 retained edges, including all new arcs regardless of slack. Omitted edges have 2·71>126+2·7, so they cannot violate the inequality. The replay is appended immediately after the [original graph constructor and d check](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md), before its result block.

```js
const M=1265,src=2247,R0=982,S=[5,11,23,7].map(p=>new Set(Array.from({length:p},(_,x)=>x*x%p)));
function cap(i){const a=i<10120?2+2*Math.floor(i/1265):18+2*(i-10120);let ans=Infinity;for(let g=4;g<=12;g++)ans=Math.min(ans,25*g+38*Math.max(24-g,a+g-1));return ans-530;}
const inv=(v,m)=>{for(let j=1;j<m;j++)if(j*v%m===1)return j;throw Error("inverse")};
const image=(r,w,m)=>{for(const e of w)r=(3*r+1)*inv(pw(e,m),m)%m;return r};
const ps=[5,11,23,7];
const hit=(e,x,j)=>{const p=ps[j],b=pw(e,p);return S[j].has(((b+3)*(x%p)+1)*inv(b,p)%p)};
const A=71029,B=71030, pairs=new Set(["1442,1892","1892,1577","1577,1442"]);
function build(threshold,cut=95,other=820){
const E=[];function add(i,j,m,s){if(s<0)throw Error("old s negative"); E.push([i,j,m,s]);}
for(const [i,j,n,g,w] of G.E){const s=d[i]+25*g+38*(n-g)-530-d[j];if(s>cut)continue;
 if(s===0&&pairs.has([i,j].join())){for(let x=0;x<7;x++){const y=image(x,w,7);if(hit(4,x,3)&&hit(4,y,3)) add(7*i+x,7*j+y,1,s);}}
 else for(let x=0;x<7;x++)for(let y=0;y<7;y++)add(7*i+x,7*j+y,1,s);
}
for(let i=0;i<G.N;i++)for(let x=0;x<7;x++){
 for(const [j,m,s] of [[A,1,d[i]+cap(i)+(i===src?threshold-782:i===2486?other-782:0)],[B,2,i<1265?d[i]+318:Infinity]])if(s<=cut)add(7*i+x,j,m,s);
 if(-d[i]<=cut){add(A,7*i+x,0,-d[i]);add(B,7*i+x,0,-d[i]);}
}
const rows=[];
for(const [src,R0,B] of [[2247,982,threshold],[2486,1221,other]])for(let n=24;n<=Math.floor(B/31);n++)for(let g=4;g<=(n-3)/2;g++){if(25*g+38*(n-g)>=B)continue;
const stats=[0,0,0,0,0,0,0], hist={}; let details=[];
for(const w of comp(n-g-4,g-1))if(w.at(-1)&1){
  ++stats[0];const word=[4,...w],y=image(R0,word,M);
  for(let c=2;c<=70;c+=2){
    ++stats[1];if(!local(4,w,c,9,3)||!local(4,w,c,16,2))continue;
    ++stats[2];if(!local(4,w,c,32,2)||(c<18&&!hit(c,y,0)))continue;
    ++stats[3];if(!local(4,w,c,81,3)||!local(4,w,c,4096,2))continue;
    ++stats[4]; if(c<18&&![1,2].every(j=>hit(c,y,j)))continue;
    ++stats[5];const k=c<18?(c/2-1)*M+y:8*M+(c-18)/2;
    const s=d[src]+25*g+38*(n-g)-530-d[k];
    for(let x=0;x<7;x++){const z=image(x,word,7);if(hit(4,x,3)&&hit(c,z,3)){
     ++stats[6]; add(7*src+x,7*k+z,1,s); hist[s]=(hist[s]??0)+1;if(s<=30)details.push([word.join(""),c,y,x,z,s,7*k+z]);}}
  }
}
 rows.push({src,n,g,stats,hist,details});
}
return {E,rows};
}
function test(E,q,p){
const N=71031,R=new Int32Array(N); let passes=0, critical=0;
for(;passes<100;passes++){let ch=false;for(const [i,j,m,s] of E){const z=R[i]+p*m-q*s;if(z>R[j]){R[j]=z;ch=true}}if(!ch)break;}
for(const [i,j,m,s] of E)if(R[j]-R[i]===p*m-q*s)critical++;
return {passes,max:R.reduce((a,b)=>Math.max(a,b),0),critical};
}


const Z=build(833,70,820),T=test(Z.E,2,7);
if(Z.E.length!==276935||T.passes!==10||T.max!==126)
 throw Error(JSON.stringify(T));
const cycle=[12572,6993,6195,26558,12572];
const weights=cycle.slice(1).map((v,i)=>{
 const e=Z.E.filter(x=>x[0]===cycle[i]&&x[1]===v).sort((a,b)=>a[3]-b[3])[0];
 if(!e)throw Error('missing witness');
 return e.slice(2);
});
if(JSON.stringify(weights)!=='[[1,0],[1,0],[1,0],[1,14]]')throw Error(weights);
console.log(T,weights);
```
