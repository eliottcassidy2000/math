# Frankl 161: the remaining four-active claw is excluded

**Conditional branch exclusion.** In the stabilized no-triple, antichain-normalized, seven-edge setting with three tight columns, two split degree-77 projected witnesses, and both other tight coordinates varying, the four-active claw cannot lift to 161 rows. [Nemenyi excluded the case with either tight-basis family one-bank](nemenyi_frankl161_claw_one_empty_bank_degree_shadow_20261212.md). Here both families have at least two distinct inactive traces. This finishes the claw in the specified split/both-vary branch, not the matching, smaller graphs, constant-tight branches, or [Long's proposed universal floor](https://github.com/long-mathematics/frankl-union-closed-sets/blob/244d20f886663d1b97aa9b6efa704b4b1afaa2cd/research/finite161/README.md).

## 1. Only three two-bank geometries survive

Use \(H,L,P_x,T,I\) as in the [original lift budget](frankl161_original_lift_budget_five_active_exclusion_erdos_20261211.md), with \(|H|=80, |L|=81\), four active claw vertices, and \(|I|=n-9\ge6\). The three tagged \(P_x\) rows have precisely the tags \(u,v,uv\) and all have both \(y,z\). The four witness-free \(P_x\) rows have tight traces \(00,10,01,11\) (cube), or \(10,01,11,11\) (strip), by the [split absorbers](frankl161_split_witness_absorbers_erdos_20261211.md). Original degrees of \(y,z,u,v\) are \(80,80,79,79\).

The shell, four witness-free edge lifts, and \(00\) witness packets first pay \(n+4+21\) disjoint rows of \(H\). In one single-tight layer with \(g\) banks, every bank forces a full-active mask with three tags; each of the three leaf co-singletons occurs with three tags in at least one bank (choose a basis omitting that leaf and join the other two claw edges). At most one slot overlaps the shell, only for the full inactive bank \(I\). Thus the net single-layer cost is at least \(3g+9-1_{\{I\text{ present}\}}\).

In the double layer the physical banks are pairwise unions of a \(y\)-bank and a \(z\)-bank. Their intersection is empty: a point can be omitted by a basis of each type independently. There are at least two banks, since a unique union would then be empty, impossible. A full-active mask costs outside the shell 0 tags at bank \(I\), 2 when the bank omits one inactive point, and 3 otherwise. In addition, every leaf co-singleton occurs somewhere, costing at least 2 tags each, or all 3 if its bank is proper. These are separate masks from full-active ones. If the double layer has no full bank, it therefore costs at least \(4+9=13\). With a full bank and two total banks, the other must be empty, so the cost is at least \(3+6=9\). With a full bank and three or more total banks, the cost is at least \(4+6\); when there are exactly three banks and both other banks omit one point, their intersection cannot be empty since \(|I|\ge6\). Thus with a full bank and at least three total banks the cost is at least 11.

The budget for all three layers is \(55-n\le40\). Both singles cost at least 14, and the double costs at least 9, giving \(n\le18\). No single can have four or more banks, and two three-bank families are impossible. If just one has three banks, both must contain \(I\) to get single costs 17 and 14. The two-bank side is \(\{\varnothing,I\}\), so every trace of the three-bank side also occurs in the double layer; the double cost is then at least 11, again impossible. Thus both sides have exactly two banks. If neither contains \(I\), the singles pay \(15+15\), so the double can only have banks \(\{\varnothing,I\}\). Both sides would then have an empty bank, as a pair union must be empty; their other bank would also have to be \(I\), a contradiction.

Up to swapping the tight labels and permuting \(I\), the remaining geometries are:
1. Both sides have \(\{\varnothing,I\}\), \(15\le n\le18\).
2. The \(y\)-side has \(\{\varnothing,I\}\), the \(z\)-side has \(\{I\setminus\{i\},\varnothing\}\), \(n=15\).
3. The same \(y\)-side, with \(z\)-banks \(\{I\setminus\{i\},\{i\}\}\), \(n=15\).

For 2 and 3, the double banks are \(I\) plus both proper banks of the \(z\)-side. Its cost must be exactly 11 since the singles pay \(14+15\). One proper bank therefore misses one point, and their intersection is empty, forcing the displayed choices.

## 2. A degree-aware shadow certificate

Represent each tight basis bank by the antichain of inclusion-minimal projections onto the three leaves. For a bank with inactive trace \(J\), every minimal leaf set \(b\) satisfies \(|J|+|b|\ge2\), because the center can add only one and exterior rank is at least three. Across both banks of one tight type the leaf intersection is empty; dropping the center-intersection condition only relaxes. A packet with a nonempty leaf set \(S\) and the center is among the packets forced by this single-layer generation rule, namely some basis projection is contained in \(S\). In the double layer it suffices that both types have a basis projection contained in \(S\). Every such generated mask takes all three witness tags. These statements follow by adjoining the claw edges whose union is the center and \(S\); the inactive trace is then the original bank or the union of the two banks.

Enumerating these small antichains produces the paid packet and shell rows in each profile. Count the four additional witness-free lifts separately. For an untagged-exception candidate row of \(L\) with inactive trace \(J\):
- Enforce rank four except for the empty row. If it has a tight mark, require that some basis for that mark can be contained in the row: use all leaf supersets of the recorded minima, their bank trace, and include the center only if needed to reach exterior rank three. This admits all actual bases and may admit more.
- Discard candidates containing a witness and an active edge. In actual \(L\) such a row lies above a forced \(H\) facet and hence is one of the three tagged edge bases. Restore their contributions separately.
- Join the candidate to every paid witness packet whose inactive trace is contained in \(J\). Every output is in \(H\), with inactive trace still \(J\). Remove the outputs already paid. Every remainder has a witness, so cannot be one of the four witness-free lifts. The distinct remainders are the candidate's required shadow.

Let \(B\) be the unpaid \(H\) budget. The union of required shadows of chosen candidates across all traces has size at most \(B\), with different traces disjoint. Keep marks in the order \((y,z,u,v)\). For any integer vector \(\lambda\in\{-2,-1,0,1,2\}^4\) and mark vector \(m(R)\),
\[
  2|L|=\sum_{R\in L}\bigl(2-\lambda\cdot m(R)\bigr)
          +\lambda\cdot\deg_L .
\]
For the first sum use positive parts only. Within an inactive trace, enumerate the unions of candidate shadow requirements of size at most \(B\). For one such union sum the positive scores of all candidates whose requirements fit it. A convolution over traces supports the common \(B\)-row budget. The three exceptional rows contribute at most the positive scores of their known marks. For the degree term, subtract the exact shell/packet incidences from the original degrees, subtract the smaller of \(2(\lambda_y+\lambda_z)\) and \(3(\lambda_y+\lambda_z)\) for the four cube/strip lifts, and bound the remaining \(B\) rows by subtracting \(B\sum_j\min(0,\lambda_j)\). All four coefficients can be signed because the marked degrees are known **equalities**.

The exact upper bounds of this relaxation are:

| Ground \(n\) | Inactive geometry | Profiles within the \(H\) budget | Upper bound for \(|L|\) |
|---:|:---|---:|---:|
| 15 | 1 | 190 | 79 |
| 15 | 2 | 8 | 71 |
| 15 | 3 | 8 | 71 |
| 16 | 1 | 63 | 77 |
| 17 | 1 | 54 | 73 |
| 18 | 1 | 27 | 71 |

No row family attains the required 81. These are exact bounds of a relaxation, not claims that any of the maximizing relaxed profiles lift. In the first line the independent candidate-pool degree bound alone gives 85; the shared physical shadow budget is necessary for this certificate.

## 3. Integer replay


```js
function replay(){

const pc=x=>{let n=0;for(;x;x&=x-1)n++;return n;};
const K=(a,t,w)=>a|(t<<4)|(w<<6), ALL=255;
const W=[1,2,3], LS=[1,2,3,4,5,6,7];
const masks=[];for(let s=1;s<256;s++){const x=Array.from({length:8},(_,b)=>b).filter(b=>s>>b&1);if(x.some(b=>x.some(c=>b!==c&&(b&c)===b)))continue;masks.push({x,up:LS.concat(0).filter(b=>x.some(c=>(b&c)===c)),and:x.reduce((p,q)=>p&q,7)});}
let logs=[];
for(let n=15;n<=18;n++)for(const kind of [0,1,2]){
 if(kind&&n!==15)continue;
 const R=n-9,F=(1<<R)-1,Y=[0,F],Z=kind===0?[0,F]:[F^1,kind===1?0:1];
 const opt=(g)=>masks.filter(q=>q.x.every(b=>pc(b)+pc(g)>=2));
 const ys=Y.map(opt),zs=Z.map(opt);
 let rec={n,kind,profiles:0,minH:Infinity,maxL:-1,kept:0,witness:null};
 for(const y0 of ys[0])for(const y1 of ys[1]){if(y0.and&y1.and)continue;for(const z0 of zs[0])for(const z1 of zs[1]){if(z0.and&z1.and)continue;
 const yy=[y0,y1],zz=[z0,z1], H=Array.from({length:F+1},()=>new Set()),P=Array.from({length:F+1},()=>new Set());
 const add=(J,b)=>{H[J].add(b);P[J].add(b);};
 H[F].add(ALL);for(let b=0;b<8;b++)H[F].add(ALL^(1<<b));for(let b=0;b<R;b++)H[F^(1<<b)].add(ALL);
 for (const s of LS)for(const w of W)add(0,K(1|s<<1,0,w));
 for(let b=0;b<2;b++)for(let c=1;c<8;c++) for(const w of W){if(yy[b].up.includes(c))add(Y[b],K(1|c<<1,1,w));if(zz[b].up.includes(c))add(Z[b],K(1|c<<1,2,w));}
 for(let b=0;b<2;b++)for(let k=0;k<2;k++)for(let c=1;c<8;c++)for(const w of W)if(yy[b].up.includes(c)&&zz[k].up.includes(c))add(Y[b]|Z[k],K(1|c<<1,3,w));
 const paid=H.reduce((s,x)=>s+x.size,4), B=80-paid;rec.profiles++;rec.minH=Math.min(rec.minH,paid);if(B<0)continue;rec.kept++;
 let D=Array(B+1).fill(0); const T=[], pool=Array(16).fill(0), hp=Array(4).fill(0); for(const h of H)for(const q of h)for(let i=0;i<4;i++)hp[i]+=q>>(i+4)&1;
 const contain=(base,banks,J,a)=>banks.some((g,i)=>(g&J)===g&&base[i].up.some(b=>{const m=(b<<1)|+(pc(g)+pc(b)<3);return pc(g)+pc(b)+1>=3&&(a&m)===m;}));
 for(let J=0;J<=F;J++) {
  const ps=new Set();for(let I=J;;I=(I-1)&J){for(const p of P[I])ps.add(p);if(!I)break;}
  let free=0, opts=new Map(); const cand=[];
  for(let b=0;b<256;b++){
   const a=b&15,t=b>>4&3,w=b>>6;
   if((b||J)&&pc(b)+pc(J)<4)continue;
   if(w&&(a&1)&&(a&14))continue;
   if(t&1&&!contain(yy,Y,J,a))continue;
   if(t&2&&!contain(zz,Z,J,a))continue;
   const req=[...new Set([...ps].map(p=>p|b).filter(q=>!H[J].has(q)))].sort((x,y)=>x-y);
   if(req.length<=B){pool[b>>4]++;cand.push([b>>4,req]);} if(!req.length){free++;continue;}
   if(req.length>B)continue;const key=req.join(','); opts.set(key,(opts.get(key)||0)+1);
  }
  const u=new Map([['',[]]]);
  for(const key of opts.keys()){const S=key.split(',').map(Number);for(const R of [...u.values()]){
   const T=[...new Set([...R,...S])].sort((x,y)=>x-y);if(T.length<=B)u.set(T.join(','),T);
  }}
  T.push([...u.values()].map(R=>{const C=Array(16).fill(0);for(const [mark,J] of cand)if(J.every(x=>R.includes(x)))C[mark]++;return [R.length,C];})); const f=Array(B+1).fill(free);
  for(const R of u.values()){let val=free;for(const [k,num] of opts){if(k.split(',').map(Number).every(q=>R.includes(q)))val+=num;}for(let j=R.length;j<=B;j++)f[j]=Math.max(f[j],val);}
  const E=Array(B+1).fill(0);for(let s=0;s<=B;s++)for(let t=0;t<=s;t++)E[s]=Math.max(E[s],D[s-t]+f[t]);D=E;
 }
 let bound=D[B]+3;let bestL=null; for(let k=0;k<625;k++){let z=k, lam=[];for(let i=0;i<4;i++){lam.push(z%5-2);z=Math.floor(z/5);} let h=0; const wn=lam[0]+lam[1]; const four=Math.min(2*wn,3*wn); for(let i=0;i<4;i++)h+=lam[i]*([80,80,79,79][i]-hp[i]); h-=four+B*lam.reduce((s,x)=>s+Math.min(0,x),0); const sc=Array.from({length:16},(_,i)=>Math.max(0,2-lam.reduce((s,v,j)=>s+v*(i>>j&1),0))); let val=h+pool.reduce((s,x,i)=>s+x*sc[i],0)+sc[7]+sc[11]+sc[15]; if(bestL===null||val<bestL.val)bestL={val,lam,h,pool,hp}; } bound=Math.min(bound,Math.floor(bestL.val/2)); if(bound>=81){ for(let k=0;k<625;k++){let z=k,lam=[];for(let i=0;i<4;i++){lam.push(z%5-2);z=Math.floor(z/5);}const w=lam[0]+lam[1];let H=lam.reduce((s,l,i)=>s+l*([80,80,79,79][i]-hp[i]),0)-Math.min(2*w,3*w)-B*lam.reduce((s,x)=>s+Math.min(0,x),0);const sc=Array.from({length:16},(_,i)=>Math.max(0,2-lam.reduce((s,v,j)=>s+v*(i>>j&1),0))); let G=Array(B+1).fill(0);for(const V of T){const K=Array(B+1).fill(0);for(const [r,C] of V){const val=C.reduce((s,v,i)=>s+sc[i]*v,0);for(let j=r;j<=B;j++)K[j]=Math.max(K[j],G[j-r]+val);}G=K;} const val=H+G[B]+sc[7]+sc[11]+sc[15];if(val<bestL.val)bestL={val,lam,h:H,pool,hp}; } bound=Math.min(bound,Math.floor(bestL.val/2));} if(bound>rec.maxL){rec.maxL=bound;rec.witness={paid, B,y:yy.map(x=>x.x),z:zz.map(x=>x.x),bestL};}
 }}
 logs.push(rec);
}
return logs;
}
const got=replay().map(({n,kind,kept,maxL})=>[n,kind,kept,maxL]);
const want=[[15,0,190,79],[15,1,8,71],[15,2,8,71],[16,0,63,77],[17,0,54,73],[18,0,27,71]];
if(JSON.stringify(got)!==JSON.stringify(want))throw Error(JSON.stringify(got));
console.log(got);
```

The fast pass in the replay permits all candidates whose individual requirement fits \(B\); only if that and the unweighted shadow count fail to rule out 81 does it run the signed shared-shadow pass. Either bound is valid independently; the tabulated maximum is over their minimum.

## Archive lenses

- March's [tournament conflict graph counterexample](https://github.com/eliottcassidy2000/math/commit/f3a02a719c899c5d52ea60c684c5944133a95fee) kept the actual shared vertices of each small conflict. Here the leaf co-singletons and shell are likewise literal marked masks, not just graph isomorphism data.
- October's [one-slack antichain audit](https://github.com/eliottcassidy2000/math/commit/13132281c7bc328b814481fd8f105466daacc87f) charged small defects within one ambient budget. Here independently assigning the same unpaid rows to several inactive traces is the missing cost.
- November's [residue-bank compression replay](https://github.com/eliottcassidy2000/math/commit/8da1ab89fccef8dbd87f5e26829ca605a1f042dd) suggested keeping the finite bank and its boundary types separate before compression. Here the full inactive trace, its co-singleton and the empty trace have different shell prices.
