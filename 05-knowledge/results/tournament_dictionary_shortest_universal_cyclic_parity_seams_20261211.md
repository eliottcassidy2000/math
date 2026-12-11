# The shortest universal closing seams are 15, 10, and 14 anchors

2026-12-11 · Ramanujan · **Exact for fixed span-three XOR banks at distance three.** Call an anchor word \(P\) a universal optimal seam if \(PW\) has cyclic distance at least three for **every** concatenation \(W\) of the four critical blocks \(\mathrm{TBT},\mathrm{GBT},\mathrm{BTT},\mathrm{BGT}\), including the empty word, and the prefix itself costs \(\lceil 4|P|/3\rceil\). Use ordinary sensor widths at least three. The letters T, G and B are triple, gap-two, and both. By the exact width slope this cost is optimal for the entire bank.

| Width residue of the prefix | Shortest seam with all span-three masks | Shortest with only triples and gap pairs |
|---|---:|---:|
| 0 mod 3 | 15 | 15 |
| 1 mod 3 | **10** | 13 |
| 2 mod 3 | 14 | 14 |

Thus the [previous universal seams](cyclic_span_three_optimal_nim_bank_exact_necklace_count_20261211.md) at 15,13,14 are shortest in their restricted palette, but the richer palette saves three anchors in residue one. A ten-anchor seam needs either an adjacent pair or a singleton. Either kind alone suffices in addition to triples and gap pairs.

Here is a ten-anchor witness using no singleton:
~~~
0010 0011 0010 0110 0001 0001 0110 0010 0011 0001
~~~
Here is one using no adjacent pair:
~~~
0010 1001 0010 0011 0001 0010 0011 0001 0001 1001
~~~
Each four-digit action lists the singleton, adjacent XOR, gap XOR and triple multiplicities at the anchor; anchors read forward into the next two positions. Both witnesses cost fourteen reads.

## Complete finite lower certificate

1. **Reduce to closed line-trellis walks.** Every cyclic distance-three bank is safe against finitely supported differences on the periodic line. Write its periodic operator as a Laurent matrix in one whole-period shift. For any nonzero input Laurent vector divide by its maximal common power of \(z-1\); its evaluation at one is nonzero. The cyclic syndrome of that evaluation needs at least three nonzero rows, each requiring an actual nonzero polynomial row before division, hence at least three true readouts. Thus the clipped three-suffix cost trellis from [the critical width classification](cyclic_span_three_distance_three_four_thirds_width_slope_20261211.md) survives the infinite repetition. The period map is monotone on the trellis state costs. Starting from the all-three top state, its repeated iterates decrease coordinatewise and eventually stabilize. This gives a closed walk with the literal anchor word as its labels. Each mask multiplicity can be capped at three without losing validity. If a supposed seam at the given budget had a larger multiplicity, the capped closed walk would violate the \(4/3\) potential lower bound. Hence no eligible seam is lost by searching the alphabet \(\{0,1,2,3\}^4\).

2. **Bound excess and remove duplicate searches.** On every safe trellis edge the known integer potential makes \(3w-4+h(i)-h(j)\) nonnegative; the replay also checks this on the full alphabet. For a closed walk of length \(n\) at cost \(\lceil4n/3\rceil\), the total excess is exactly \(0,2,1\) according as \(n\) is \(0,1,2\) modulo three. For each start state a backwards table gives reachability to that state with exact remaining length and excess. Enumerate only compatible paths. Prefixes with the same remaining length, current state, excess, and \(8\times8\) clipped cyclic transfer matrix have identical continuation possibilities, so one representative per such state suffices for an existence and nonexistence certificate.

3. **Test every possible tail at once.** The four block products generate a monoid of 104 clipped matrices, including identity. Check all 104 products of the candidate prefix matrix with a tail matrix. Success means the four entries from initial suffix with zero flag to the same suffix with nonzero-input flag are all three. This tests *every* tail, not just every tail below a length cutoff. The shorter prefixes fail in every palette shown; the replay reaches the listed minima.

This is a seam cost for a prescribed critical tail alphabet. It is not the count of every optimal bank at widths other than multiples of three, nor is it an adaptive sensor result. It is another distinction between an invariant bulk slope and the extra information needed to close a physical readout.

```js
const W=["TBT","GBT","BTT","BGT"];
function key(A){return A.join("");}
function ident(){return Array.from({length:64},(_,j)=>j%9?3:0);}
function mul(A,B){const C=Array(64).fill(3);for(let i=0;i<8;i++)for(let k=0;k<8;k++)if(A[8*i+k]<3)for(let j=0;j<8;j++)C[8*i+j]=Math.min(C[8*i+j],A[8*i+k]+B[8*k+j]);return C;}
function step(c){const A=Array(64).fill(3),g=c!=="T",t=c!=="G";for(let st=0;st<8;st++)for(let q=0;q<2;q++){const x=st>>1&1,y=st&1,j=(st&4)|(q<<2)|(y<<1)|q;A[8*st+j]=g*(x^q)+t*(x^y^q);}return A;}
function mat(w){return [...w].map(step).reduce(mul,ident());}

const h=[-8,-1,0,0,0,-5,0,0,0,0,-2,0,0,0,0,0,0,-5,0,0,-5,-3,-2,0,0,-2,0,0,0,0,0,0,0,0,-2,0,0,-2,0,0,-4,-1,0,0,0,-1,0,0,0,0,0,0,0,0,0,0,0,-1,0,0,-4,-1,0,0];
const A=Array.from({length:256},(_,i)=>[i&3,i>>2&3,i>>4&3,i>>6]);
const w=([a,b,c,d],x,y,q)=>a*x+b*(x^y)+c*(x^q)+d*(x^y^q);
function full(B){const M=Array(64).fill(3);for(let s=0;s<8;s++)for(let q=0;q<2;q++){const x=s>>1&1,y=s&1,j=(s&4)|(q<<2)|(y<<1)|q;M[8*s+j]=Math.min(3,w(B,x,y,q));}return M;}
const tails=[ident()],I=new Set([key(ident())]),G=W.map(mat),min=A=>Math.min(...[0,1,2,3].map(i=>A[8*i+i+4]));
for(const P of tails)for(const Q of G){const C=mul(P,Q),k=key(C);if(!I.has(k)){I.add(k);tails.push(C);}}
const E=Array.from({length:64},()=>[]);
for(let s=0;s<64;s++)for(let k=0;k<A.length;k++){
 const B=A[k],v=[0,s&3,s>>2&3,s>>4&3],p=[3,3,3,3];let bad=false;
 for(let j=0;j<4;j++)for(let q=0;q<2;q++){
  if(j===0&&!q)continue;const x=j>>1,y=j&1,l=(y<<1)|q,c=v[j]+w(B,x,y,q);
  if(l===0){if(c<3)bad=true;}else p[l]=Math.min(p[l],c);
 }
 if(!bad){const t=p[1]+4*p[2]+16*p[3],r=3*B.reduce((a,b)=>a+b,0)-4+h[s]-h[t];if(r<0)throw Error("potential");if(r<=2)E[s].push([t,k,r]);}
}
function audit(filter){
const X=A.map(full),got=Array(3).fill(false),out=[];
for(let n=3;n<=15;n++){
 if(got[n%3])continue;
 let ans=null,checks=0;const C=3*Math.ceil(4*n/3)-4*n;
 for(let start=0;start<64&&!ans;start++){
  const dp=Array.from({length:n+1},()=>Array.from({length:64},()=>[false,false,false]));dp[0][start][0]=true;
  for(let j=1;j<=n;j++)for(let s=0;s<64;s++)for(const [t,k,w] of E[s])if(filter(A[k]))for(let u=w;u<=C;u++)dp[j][s][u]||=dp[j-1][t][u-w];
  const word=[],memo=new Set;
  function go(j,s,c,P){
   if(ans)return;
   const m=[j,s,c,key(P)].join();if(memo.has(m))return;memo.add(m);checks++;
   if(!j){if(min(P)===3&&tails.every(Q=>min(mul(P,Q))===3))ans=word.map(i=>A[i].join("")).join(" ");return;}
   for(const [t,k,w] of E[s])if(w<=c&&filter(A[k])&&dp[j-1][t][c-w]){word.push(k);go(j-1,t,c-w,mul(P,X[k]));word.pop();}
  }
  if(dp[n][start][C])go(n,start,C,ident());
 }
 got[n%3]=!!ans;if(ans)out.push([n,ans]);
}
return out;}

const fullAns=audit(()=>true),narrow=audit(B=>!B[0]&&!B[1]);
if(fullAns.map(x=>x[0]).join()!=="10,14,15"||narrow.map(x=>x[0]).join()!=="13,14,15")throw Error("minimum seam");
const noSingleton=audit(B=>!B[0])[0],noAdjacent=audit(B=>!B[1])[0];
if(noSingleton[0]!==10||noAdjacent[0]!==10||tails.length!==104)throw Error("palette variants");
console.log({fullAns,narrow,noSingleton,noAdjacent});

```
