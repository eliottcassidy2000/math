# Fold the Pascal escape code before testing the integer windows

**Proved.** For a named stencil of length (n), nearest-parity decoding into `Delta^h p=0` takes linear many scalar operations for arbitrary coordinate costs, pins and erasures. The same fold counts all minimizers. Applied to the named 45-site cap-three comparison with literal 1 pinned at site 9, the minimum parity-change distance is **8** to a hot integer lift under the original numeric caps, against 3 in the unrestricted parity-escape experiment. Exactly four parity supports attain 8. This is not a prime perturbation or an all-depth Gilbreath theorem.

## One fold, one recursive problem

Pad the length to the next power of two (P), giving each padded coordinate cost 0 for either bit. A word satisfying `Delta^h p=0` is the projection of a unique word in (C(P,h)) for (0<=h<=n), defined by the first (h) Newton coefficients (c_j): `p_i = XOR_(j submask i, j<h) c_j`. The uniqueness follows from the triangular read of the first (h) bits. A pin is an infinite cost on its opposite value.

Let (P=2q). Lucas gives two exact cases:
- (h<=q): the two halves equal the same word (u) in (C(q,h)). Add the costs of the two copies at each site.
- (h>q): the halves are (u,u+v), where (u) is entirely free and (v) belongs to (C(q,h-q)). For each candidate value (z=v_i), replace its two costs by `min_{b=0,1} (L_i(b)+R_i(b XOR z))`. There is no independent second recursive subproblem.

The base cases (h=0) and (h=P) force all bits zero or let them be individually free. For counts, multiply independent counts and add counts at tied minima. The reduction work is proportional to (P+P/2+...); the claim is about arithmetic operations, not bit cost for large exact counts. Store local minimizers to lift a word, or keep the ordinary sum/product of formal weights for the entire weight enumerator with the same operation count (not coefficient-materialization cost). Affine highest-bit constraints are handled by translating the input costs by the appropriate Newton column.

The same argument works over a fixed prime field: at (P=pq), write (h=tq+r). For each (i<q), the block-coordinate function (b\mapsto x_{bq+i}) has Newton degree at most (t), lower coefficients freely chosen per lane, and the degree-(t) coefficients across lanes in (C(q,r)). This is Lucas in the top digit. Minimize each lane over (p^t) choices at fixed degree-(t) coefficient, then recurse only on that vector. This decodes linear Pascal parity constraints, not the nonlinear odd-sign trap.

## Put the height conditions into the same costs

For nonzero parity, let (a-1) be its last nonzero Newton coefficient, so the last odd row is the all-one row at depth (a-1). The even-apex high bit in the cap-three comparison is the XOR of extreme-height products on the windows `[j,j+a-1]`, with `j submask (n-a)`; see the [cap-three interval polynomial](https://github.com/eliottcassidy2000/math/commit/9a52b512f075feb833733ab4338f4708ae21315d). A product survives exactly when every odd coordinate in the window can be 3: any odd site of cap at most 2 is forbidden, while even sites can be 0. Outside, only the caps and the fixed pins apply.

For the box below, the first ten heights have caps 0/1 and all suffix caps are 2/3. When (a>=11), every candidate window ends in the suffix. A surviving window's last site is a free extreme-height variable, and the projected products of different surviving windows have distinct last free sites. Thus there is no cancellation between them. Minimize each window using the fold on (C(P,a-1)), translating by the Newton column (a-1) to force that top coefficient on. For (a<=10), enumerate the 1,024 short Newton tapes and XOR the projected monomials directly; include the all-even tape, for which the high-bit constant cancels at depth 44. At the optimum deduplicate parity words shared by several windows. This uses the same coordinate constraints on both views, rather than treating the parity optimum as an integer lift.

## Exact named result

Reference parity: `010110000100010001000100110011111000100110010`.

Caps: `0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2`. Sites are zero-based and site 9 is held at literal 1.

- [Collaborator's three-pair cube](https://app.slack.com/archives/C0CR5PHT4LR/p1797190974371119): eight distance-three words if caps other than the pin are dropped. Keeping only cap-zero constraints leaves one of those words, flipping `{32,37,40}`; it is not a hot lift in the full box.
- For lengths at most 10, the full box requires at least 16 changes. For lengths at least 11 the fold gives minimum **8**. Only `(a,j)=(30,10),(30,11),(31,10)` attain it; their minimizing-word counts are 1, 1, 3. The first two words coincide.
- The four minimum supports are `{1,3,32,39,40,41,43} union {k}` with `k=24,28,30,31`. All four have an integer apex of 2 in ordinary replay.
- In the same full box: protect site 1 too, and the minimum becomes 14; protect site 3 instead, and it becomes 15; protecting site 4 alone leaves 8. Protecting both 1 and 3 as well as 9 rules out all escapes, consistent with the earlier [exact pin census](https://github.com/eliottcassidy2000/math/commit/70993df1f67ed5e28eff80b27058b7cb44de6c88).

The fold agreed with brute-force enumeration on 1,724 weighted/pinned cases of dyadic lengths through 16. Here are the minimizing supports and integer witnesses (rows written as digit strings):
- `1,3,31,32,39,40,41,43`: `000010000120030003000300330033300000300001222`
- `1,3,24,32,39,40,41,43`: `000010000100030003000300030033330000300001222`
- `1,3,28,32,39,40,41,43`: `000010000100030003000300330003330000300001222`
- `1,3,30,32,39,40,41,43`: `000010000100030003000300330033030000300001222`

### Replay

```js
const solve=(function solve(cost,h){
 const P=cost.length, I=[Infinity,0n];
 const mul=(a,b)=>a[1]&&b[1]?[a[0]+b[0],a[1]*b[1]]:I;
 const add=(a,b)=>a[0]<b[0]?a:b[0]<a[0]?b:[a[0],a[1]+b[1]];
 if(!h)return cost.reduce((a,b)=>mul(a,b[0]),[0,1n]);
 if(h===P)return cost.reduce((a,b)=>mul(a,add(...b)),[0,1n]);
 const q=P/2, nxt=[];
 for(let j=0;j<q;j++){ const [a,b]=[cost[j],cost[j+q]];
  nxt.push([0,1].map(z=>h<=q?mul(a[z],b[z]):add(mul(a[0],b[z]),mul(a[1],b[z^1]))));}
 return solve(nxt,h<=q?h:h-q);
});
const p="010110000100010001000100110011111000100110010",n=p.length,box=[0,1,0,1,1,0,0,0,0,1,2,2,2,3,2,2,2,3,2,2,2,3,2,2,3,3,2,2,3,3,3,3,3,2,2,2,3,2,2,3,3,2,2,3,2];
const make=function make(a,j,freeze){return Array.from({length:64},(_,i)=>[0,1].map(y=>{const z=y^+((i&(a-1))===a-1);
 if(i>=n)return [0,1n];if((freeze.includes(i)&&z!==+p[i])||(box[i]===0&&z)||(j<=i&&i<j+a&&z&&box[i]<3))return [Infinity,0n];return [+(z!==+p[i]),1n];}));};
const small=function small(freeze){let best=Infinity, m=[];
 for(let x=0;x<1024;x++){
  const bits=Array.from({length:n},(_,i)=>{let z=0;for(let j=i;;j=(j-1)&i){z^=j<10?((x>>j)&1):0;if(!j)break;}return z;});
  if(bits.some((b,i)=>b>box[i]||(freeze.includes(i)&&b!==+p[i])))continue;
  const a=x?32-Math.clz32(x):1, starts=Array.from({length:n-a+1},(_,i)=>i).filter(i=>(i&(n-a))===i);
  const zero=bits.map((b,i)=>b&&box[i]<3), free=box.map((c,i)=>c>=2&&!zero[i]); const terms=new Set();
  const toggle=x=>terms.has(x)?terms.delete(x):terms.add(x);
  for(const j of starts){let mask=0n;for(let i=j;i<j+a;i++){if(zero[i]){mask=null;break;}if(free[i])mask|=1n<<BigInt(i);}if(mask!==null)toggle(mask);}
  if(!terms.size)continue;
  const d=bits.reduce((s,b,i)=>s+(b!==+p[i]),0);if(d<best){best=d;m=[];}if(d===best)m.push(x);
 }return {best,m};};
const large=function large(f){let best=Infinity, rows=[]; for(let a=11;a<=n;a++)for(let j=0;j<=n-a;j++)if((j&(n-a))===j){
 const [d,c]=solve(make(a,j,f),a-1); if(d<best){best=d;rows=[];} if(d===best&&c)rows.push([a,j,String(c)]);
 }return {best,rows};};
for (const f of [[9],[9,1],[9,3],[9,4],[9,1,3]]) console.log(f,small(f),large(f));
```

## Connections used

- [Quintic Frobenius observers](https://github.com/eliottcassidy2000/math/commit/709bc16642a69d8d04cf8daeea9a60d3808b5344): compress a state space only relative to a specified family of reads. Here the fold transports the entire local cost pair, and thereby also works when the next pin changes.
- [Square-zero simplex packing](https://github.com/eliottcassidy2000/math/commit/cc2a741b7e14507a9c46ac57073bcbaa3937e8a3): volume is not a witness of an admissible simultaneous placement. The height windows impose placement constraints on the shortest codeword, taking the distance from 3 to 8.
- [Binary reciprocity graph](https://github.com/eliottcassidy2000/math/commit/e1e6650334ba7fad32f0b6b74cf3d74ecdc7d729): incidence rather than adjacency carries the localization kernel. Here the comparison is the XOR across aligned lanes, not adjacency in the top tape.
