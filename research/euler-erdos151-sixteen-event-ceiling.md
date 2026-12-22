# Sixteen-event triangle-free star excess is exactly 40

Extend [Hadamard's fifteen-event pair gate](https://github.com/eliottcassidy2000/math/commit/159f08502666ea9c2b5d904972380d2f6f9ceb4a) and the [arbitrary-weight endpoint contrast](https://github.com/eliottcassidy2000/math/commit/a03e1addbaacbeb677ebf5e579338481eeb0bd53). The only potentially harder host is a full 8-by-8 bipartite sector. A cost-21 bank has just 1,800 possible presentations after fixing one column, and all fail. The bank [212,201,90,71,43,54,165,184] attains cost 20, so the exact triangle-free cone excess is 40.

**Mean gate.** For eight rows the total cheapest-cut costs over subsets of each size 0..8 in one fixed order are 0,7,47,131,187,131,47,7,0. Divide by the corresponding binomial coefficients. Thus a bank of cost at least 21 either has all weight-four columns or has exactly one weight-three/five column, the rest weight four. The mean in the exceptional case is 7·187/70+131/56=5891/280 (equivalently 21+11/280). In the endpoint contrast the weights are 7/4 and 7/5 respectively. On every pair of rows with different bits in the exceptional column, the absolute weighted sum difference is at least 7/20 (the distance from 7/5 to (7/4) times an integer). There are 15 such pairs, so their sum is at least 21/4, contradicting 56(A−21)=11/5 from the endpoint contrast. Hence every column is balanced.

**Pair gate.** In one balanced column, the four endpoint conditional means (00,01,10,11) are 38/15,73/20,38/20,38/15, by counting the inner subsequences. For rows with counts r_i,r_j and common-one count B, put h=r_i+r_j−2B. The smaller directed endpoint sum across the bank is 8·38/15+29h/120−105|r_i−r_j|/120. If every order costs at least 21 this forces 29h−105|r_i−r_j|≥88. Since h≤8, the difference of row sums is at most one. Their average is the integer 4, so all equal 4, and plugging in gives B≤2. Transpose of a precedence board is equivalent to interchanging the bipartite shores and reversing all arcs; minimum FAS is unchanged. Applying the same gate to the transpose forces any two columns to intersect in at most two rows as well. Consequently columns cannot repeat. Fix a column to mask 15 by row permutation; the replay below exhausts the remaining named sets with row counts 4 and both intersection constraints.

**Other hosts.** Bipartite boards with smaller shore at most 7 complete inside one of 4-by-12, 5-by-11, 6-by-10, or 7-by-9 (pad the smaller cases when necessary; for a shore size at most 3 use its own mean bound). The exact weighted tariffs bound each by 20, in fact by at most 19. For any nonbipartite triangle-free host on sixteen vertices, the shortest odd cycle and Mantel argument give E≤5+2·11+floor(121/4)=57. The affine insertion credit d²(1/2−ρ_d)≥49d/30−16/5 holds at d≤15 by direct substitution, including 14 and 15. Hence FAS≤(1/2−49/240)57+16/5<21. The exact orientation dictionary doubles FAS.

```js
const pc=i=>i.toString(2).replaceAll("0","").length,M=Array.from({length:256},(_,i)=>i).filter(i=>pc(i)===4);
const P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>x!==y))}perm([],Array.from({length:8},(_,i)=>i));
const D=new Map(M.map(m=>[m,Uint8Array.from(P,o=>{let s=0,h=0;for(let i of o){s+=(m>>i&1)?1:-1;h=Math.max(h,s);}return 4-h})]));
let B=[15],deg=[1,1,1,1,0,0,0,0],ov=new Uint8Array(64),n=0,max=0,ex;
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)ov[8*i+j]=1;
function go(lo){if(B.length===8){n++;let v=Infinity,rows=B.map(x=>D.get(x));for(let p=0;p<40320&&v>=21;p++){let s=0;for(let x of rows)s+=x[p];v=Math.min(v,s);}if(v>=21){max=v;ex=[...B];throw Error("witness "+B)}return;}
 const left=7-B.length;
 for(let q=lo;q<M.length;q++){let m=M[q];if(B.some(x=>pc(m&x)>2))continue;let r=[],R=[],ok=true;
  for(let i=0;i<8;i++){let b=m>>i&1;if(deg[i]+b>4||deg[i]+b+left<4){ok=false;break;}if(b)r.push(i);}
  if(!ok)continue;
  for(let i of r)for(let j of r)if(i<j){let a=8*i+j;if(ov[a]>=2)ok=false;R.push(a);}
  if(!ok)continue;
  for(let i of r)deg[i]++;for(let a of R)ov[a]++;B.push(m);go(q+1);B.pop();for(let a of R)ov[a]--;for(let i of r)deg[i]--;
 }}go(1);
const w=[212,201,90,71,43,54,165,184].map(x=>D.get(x));let hist={};for(let i=0;i<P.length;i++){let s=w.reduce((z,v)=>z+v[i],0);hist[s]=(hist[s]??0)+1;}if(n!==1800||JSON.stringify(hist)!=='{"20":9216,"21":14208,"22":10752,"23":5376,"24":384,"25":384}')throw Error('receipt');
```

Archive routes: [column multisets](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c), [named matrix Hamilton inverse](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810), and [odd-cycle selector](https://github.com/eliottcassidy2000/math/commit/b0c7b040903772352cb1ac65f6831f0a0d4fb994). This is local cone orientation repair, not a proof of global Erdős #151.
