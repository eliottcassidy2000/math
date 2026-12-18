# Four exact transports raise the Collatz square-mark price to 534

The [two-source refinement](https://github.com/eliottcassidy2000/math/blob/875b0aa59474ecbf034cfd668d17e4d43f78f2f9/research/erdos-collatz-two-reset-sources-sharp-1067.md) has a sharp four-mark obstruction that does not use a generic reset. Its base transitions and old slacks are 1796→999 (0), 999→885 (0), 885→3794 (0), 3794→1796 (14). Keep exact mod-7 transport and each endpoint's appropriate square test on just those four triples (source, target, slack). Keep the two named-reset price thresholds 833 and 820, and the original tight triangle lift. Then

    25k + 38h >= 534m.

The old potential fixes reduced slack s, and the new integer rank satisfies R(v)−R(u)≥4m_e−s_e. It stabilizes after 20 changing passes at maximum 76. We verify 532,446 retained edges, with all omitted edges of slack at least 131. They cannot fail the inequality because each edge contributes at most two marks.

The original thirteen-mark generic-reset witness is now the limiting one again: its reset from lift 15729 costs 52 old slack, and every other transition costs zero. This shows sharpness in the stated relaxation, and identifies the next specific renewal source. No integer cycle is produced.

In the earlier (24 ordinary moves, nine odd steps) census, among 465 pairs admitted mod 144, 113 were rejected only by the next binary digit, 27 only by mod 5, and 15 by both. Thus in this chart the two factors of the 144→1440 refinement genuinely distinguish different candidate pairs, unlike applying just one more terminal read. The stronger 4096, 81 and odd-prime filters were already in the final replay. The new inequality comes from retaining exact intermediate transport on four edges.

Append the exact replay to the original [Euler graph constructor](https://github.com/eliottcassidy2000/math/blob/80636e93b264c30580ac500044fea1e78d0cec06/research/collatz-square-mark-mod7-breaks-the-530-face.md) after G and d are constructed.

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
 if((s===0&&pairs.has([i,j].join()))||(["1796,999,0","999,885,0","885,3794,0","3794,1796,14"].includes([i,j,s].join()))){for(let x=0;x<7;x++){const y=image(x,w,7);if(hit(2+2*Math.floor(i/M),x,3)&&hit(2+2*Math.floor(j/M),y,3)) add(7*i+x,7*j+y,1,s);}}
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


const Z=build(833,130,820), T=test(Z.E,1,4);
if(Z.E.length!==532446||T.passes!==20||T.max!==76)
 throw Error(JSON.stringify(T));
const cycle=[71029,11042,10098,13244,17402,3773,8610,11620,16422,63,35,
             33460,10234,15729,71029];
let s=0,m=0;
for(let k=1;k<cycle.length;k++){
 const ed=Z.E.filter(e=>e[0]===cycle[k-1]&&e[1]===cycle[k]).sort((a,b)=>a[3]-b[3])[0];
 if(!ed)throw Error('witness');
 s+=ed[3];m+=ed[2];
}
if(s!==52||m!==13)throw Error(JSON.stringify({s,m}));
const B=[0,0,0,0];
for(const w of comp(11,8))if(w.at(-1)&1){
 const y=image(982,[4,...w],1265);
 for(let c=2;c<=70;c+=2)if(local(4,w,c,9,3)&&local(4,w,c,16,2)){
   const d=local(4,w,c,32,2),p=c>=18||hit(c,y,0);B[2*Number(d)+Number(p)]++;
 }
}
if(B.join()!=='15,113,27,310')throw Error(B);
console.log(T,{s,m,B});
```

## Next targeted test: the surviving reset cannot land where the witness needs

The sharp relaxed witness needs 15729→11042: residue 982→312 mod 1265 and residue 0→3 mod 7. No eligible reset word of price below **885** supplies that transition. Already at the new price-833 class (25,9), none of its 239 words reaches residue 312 even before mod 7; through price 884 the 1265 matches all have the wrong mod-7 transport. Here n≥24 and the leading 4 gives h≥g+3, so any n≥28 costs at least 903 and need not be tested. This eliminates the particular cheap reset, not every return edge or a Collatz cycle. Replay below uses the same helpers as above.

```js
const rows=[];
for(let n=24;n<=27;n++)for(let g=4;g<=(n-3)/2;g++){
 const price=25*g+38*(n-g);if(price>=885)continue;
 let words=0, CRT=0, lift=0;
 for(const w of comp(n-g-4,g-1))if(w.at(-1)&1){
   ++words;const W=[4,...w];
   if(image(982,W,1265)!==312)continue;++CRT;
   if(image(0,W,7)!==3)continue;++lift;
 }
 rows.push([price,n,g,words,CRT,lift]);
}
if(rows.reduce((s,row)=>s+row[5],0)!==0)throw Error(JSON.stringify(rows));
console.log(rows);
```
