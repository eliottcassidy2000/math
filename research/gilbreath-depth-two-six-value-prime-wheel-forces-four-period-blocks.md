# At depth two the prime-3 wheel forces four-period blocks without sign reads

The [periodic signed-window transfer](https://github.com/eliottcassidy2000/math/blob/928b0285371c64161662878641123ae2ffe147db/research/gilbreath-periodic-sign-transfer-odd-moduli-prime-run-cap.md) assumes periodic comparison data. Here a small prime wheel replaces that assumption in one concrete six-value model.

Let actual consecutive primes above 3 have half-gaps in the two integer bands
`{B,B+1,B+2}` and `{B+H,B+H+1,B+H+2}`, with B≥1 and H≥7. Suppose a run of depth-two outputs is hotter than 2 and is constant modulo 3. Then **apart from at most eight transition windows, it consists of at most two pieces whose raw half-gaps repeat with period four** (on the periodic portions). No comparison sign or corrected-row period is an input. In an interval [X,2X] this gives O(log X) heat-run length. There is also O(log(2+B+H)) in terms of the gap sizes alone. The theorem does not show that a general actual long hot run has two such narrow bands.

## Why the graph is exact

At depth two, if the two end gaps of a triple have the same band, the reverse triangle inequality bounds its output by 2. If they have opposite bands, one inner difference is at least H−2 and the other is at most 2: the output is at least H−4≥3. In the hot case its signed value as a function of H has slope +1, so the output mod 3 depends only on the two input band parameters mod 3 and the letters of the triple. In fact B cancels from the differences.

Keep the two current letters i,j and the first prime's residue r mod 3 as the state. A step appends k, checks the exact hot residue on the whole triple, and moves r by the ordinary gap 2x_i. Every actual prime must be nonzero mod 3, so all four primes in the window are checked. There are nine starting phase pairs (B,H) mod 3 and three output residues. Every cyclic strongly connected component in these 27 finite graphs is a simple 4-cycle. A directed path in the condensation graph meets at most two such components and at most seven acyclic vertices. Each cyclic component contributes an exact period-four run; the path between components and outside them uses at most eight transition edges. The isolated vertices for residue zero do not create walks with edges and are harmless in these bounds. The exact replay below needs no unproved prime distribution or sign assumptions.

## Actual witness

Consecutive primes
`2091703, 2091707, 2091709, 2091737, 2091763, 2091769, 2091773, 2091797`
give half-gaps (2,1,14,13,3,2,12) and second differences (12,12,9,9,9). All six possible half-gaps occur in the bands [1,3] and [12,14]. Band plus parity does not distinguish the input, and we did not pin the comparisons.

Each 4-cycle has two low and two high letters (the band bit toggles on offset two). Taking every fourth boundary in a cyclic piece of actual primes gives an arithmetic progression of stride A≤8B+4H+16. If it has at least 2q terms and q does not divide A, there are two distinct boundary primes divisible by q, impossible. Thus the primorial up to half the term count divides A. This proves the stride-bound version by the elementary primorial estimate, even if the first boundary is itself a small prime. In [X,2X] one may also use A≤X whenever a full step occurs.

## Exact replay (state lengths are in vertices)

```js
function graph(b,h,y) {
 const mod = x => (x%3+3)%3;
 const v = i => i%3+Math.floor(i/3)*(12+h);
 const step = i => 2*(b+i%3+h*Math.floor(i/3));
 const n=108, E=Array.from({length:n},()=>[]);
 for(let i=0;i<6;i++) for(let j=0;j<6;j++) for(let k=0;k<6;k++){
  const a=Math.abs(v(i)-v(j)), b1=Math.abs(v(k)-v(j));
  if((i<3)===(k<3) || mod(Math.abs(a-b1))!==y) continue;
  for(let r=1;r<=2;r++){
   const s=mod(r+step(i));
   if(s&&mod(s+step(j))&&mod(s+step(j)+step(k))) E[(i*6+j)*3+r].push((j*6+k)*3+s);
  }
 }
 const R=Array.from({length:n},()=>new Uint8Array(n));
 for(let i=0;i<n;i++){R[i][i]=1;for(const j of E[i])R[i][j]=1;}
 for(let k=0;k<n;k++)for(let i=0;i<n;i++)if(R[i][k])for(let j=0;j<n;j++)R[i][j]|=R[k][j];
 const id=Array(n).fill(-1),C=[];
 for(let i=0;i<n;i++)if(id[i]<0){const z=[];for(let j=i;j<n;j++)if(R[i][j]&&R[j][i]){id[j]=C.length;z.push(j);} C.push(z);}
 const cyc=C.map(c=>+(c.length>1||E[c[0]].includes(c[0])));
 const after=C.map(()=>new Set());
 for(let i=0;i<n;i++)for(const j of E[i])if(id[i]!==id[j])after[id[i]].add(id[j]);
 const lengths=[];let total=0;
 for(let i=0;i<C.length;i++)if(cyc[i]){total++;lengths.push(C[i].length);for(const v of C[i])if(E[v].filter(w=>id[w]===i).length!==1)throw Error("branch");}
 const memo=[];
 function walk(i){if(memo[i])return memo[i];const tails=[...after[i]].map(walk);
  return memo[i]=[cyc[i]+Math.max(0,...tails.map(t=>t[0])),1-cyc[i]+Math.max(0,...tails.map(t=>t[1]))];
 }
 const paths=C.map((_,i)=>walk(i));
 return {b,h,y,total,lengths,maxC:Math.max(...paths.map(p=>p[0])),maxOther:Math.max(...paths.map(p=>p[1]))};
}
const all=[];
for(let b=0;b<3;b++)for(let h=0;h<3;h++)for(let y=0;y<3;y++)
 all.push(graph(b,h,y));
if(all.filter(z=>z.total).length!==14||
   all.reduce((s,z)=>s+z.total,0)!==38||
   all.some(z=>z.lengths.some(t=>t!==4)||z.maxC>2||z.maxOther>7))
 throw Error("phase census");
```
