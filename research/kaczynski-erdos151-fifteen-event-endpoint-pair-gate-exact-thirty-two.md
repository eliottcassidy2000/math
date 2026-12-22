# Fifteen-event triangle-free star excess is 32

2026-12-22. This follows Euler's [15-event 30–34 bracket and unbalanced-column endpoint extension](https://github.com/eliottcassidy2000/math/commit/a03e1addbaacbeb677ebf5e579338481eeb0bd53). The sharpened pair gate below reduces the only hard 7×8 bank to 511,178 exact checks, and the nonbipartite case to 6,420 dense host charts. The lower 7×8 witness is [120,23,67,78,101,26,49,44], of exact FAS 16.

## Pair-conditioned gate at seven rows

Every unit 7×8 bank of cost >=17 has all balanced columns (weight 3 or 4): maximum mean 608/35; one unbalanced column loses >=58/105. Use the endpoint theorem from the [14-event closure](https://github.com/eliottcassidy2000/math/commit/975a9b2e04182e87c7a75276e38201bd1326d0d2), so
  sum_(i<j)|r_i-r_j| <= 7*6*(608/35-17)/(3/2)=52/5 <11.
The row sums have range at most one (range two already gives pair sum>=12). The counts of the larger and smaller row sums may therefore only split 1+6,2+5, or be all equal. Complement/reverse if necessary to make t, the number of weight-four columns, <=4. Since total ones=24+t, the only possible profiles are t=2 (two rows of sum 3, five of sum 4), t=3 (one row sum 3, six sum 4), or t=4 (all sum 4).

Now represent each weight-three column by its selected triple and each weight-four column by its complemented (minority) triple. Write m_i for minority degree and B_ij for minority triples containing both rows. The conditional costs for endpoint bits in minority notation are: both majority -> 12/5, both minority -> 9/5, different -> 29/10 or 14/10. These are obtained by enumerating the five inner positions (each is a fixed 3/4-bit walk). Thus requiring both endpoint orders to have mean >=17 implies
```
2 B_ij + 5(m_i+m_j) + 15 |r_i-r_j| <= 44.
```
This is a real second-order constraint, not just a weighted sum balance.

- t=3: denote the sole smaller row by a. Sum the six inequalities pairing a with the others. Since sum m=24 and sum_(j≠a) B_aj=2m_a, get 29m_a+120<=174, hence m_a<=1. But r_a=t+a_a-b_a=3 means its positive and negative minority degrees a_a,b_a equal, so m_a is even, hence 0. All minority triples avoid this row.
- t=2: let S be the sum of minority degrees of the two smaller rows. Sum the ten crossing inequalities and drop B>=0, giving 15S+240<=290, so S<=3. Each of the two smaller rows has a_i-b_i=1, hence odd positive minority degree; both must have degree 1, entirely in the positive triples. The negative triples avoid them.
- t=4: all rows have a_i=b_i, i.e. the positive and negative four-column banks share the exact labeled degree vector.

We now enumerate each of these three cases with prescribed residual degrees; only 29,320, 114,400, and 367,458 banks respectively survive. Each has an order costing <=16. The integer replay below also verifies the lower witness. This is not the full 70-mask multiset census.

```js
const n=7,P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>y!==x))}perm([],Array.from({length:7},(_,i)=>i));
const pc=x=>x.toString(2).replace(/0/g,"").length,M=Array.from({length:128},(_,i)=>i).filter(x=>pc(x)===3);
const D=Array.from({length:128},(_,a)=>P.map(o=>{let x=0,m=0;for(let j of o){x+=a>>j&1?1:-1;m=Math.max(x,m)}return pc(a)-m}));
let stats={};function tryB(B,t){stats[t]=(stats[t]||0)+1;for(let j=0;j<P.length;j++){let s=0;for(let a of B)s+=D[a][j];if(s<=16)return}throw Error("cost17 "+B)}
function searchMasks(allowed,k,need,callback,B=[],start=0){if(!k){if(need.every(x=>!x))callback(B.slice());return}for(let x=start;x<allowed.length;x++){let a=allowed[x],ok=true;for(let j=0;j<7;j++){let z=need[j]-(a>>j&1);if(z<0||z>k-1){ok=false;break}}if(!ok)continue;for(let j=0;j<7;j++)need[j]-=a>>j&1;B.push(a);searchMasks(allowed,k-1,need,callback,B,x);B.pop();for(let j=0;j<7;j++)need[j]+=a>>j&1;}}
const high=M.filter(a=>!(a&3));for(let i=0;i<high.length;i++)for(let j=i;j<high.length;j++){let N=[high[i],high[j]],need=Array.from({length:7},(_,v)=>v<2?1:2+N.reduce((s,a)=>s+(a>>v&1),0));searchMasks(M,6,need,B=>tryB([...B,...N.map(x=>127^x)],2))}
const no0=M.filter(a=>!(a&1));for(let i=0;i<no0.length;i++)for(let j=i;j<no0.length;j++)for(let k=j;k<no0.length;k++){let N=[no0[i],no0[j],no0[k]],need=Array.from({length:7},(_,v)=>v===0?0:1+N.reduce((s,a)=>s+(a>>v&1),0));searchMasks(no0,5,need,B=>tryB([...B,...N.map(x=>127^x)],3))}
const groups=new Map();function lists(k,start,B,deg,callback){if(!k){callback(B.slice(),deg.slice());return}for(let i=start;i<M.length;i++){let a=M[i];B.push(a);for(let j=0;j<7;j++)deg[j]+=a>>j&1;lists(k-1,i,B,deg,callback);B.pop();for(let j=0;j<7;j++)deg[j]-=a>>j&1}}
lists(4,0,[],Array(7).fill(0),(B,d)=>{let key=d.join("");let z=groups.get(key);if(!z)groups.set(key,z=[]);z.push(B)});
lists(3,0,[7],[1,1,1,0,0,0,0],(B,d)=>{for(let N of groups.get(d.join(""))||[])tryB([...B,...N.map(x=>127^x)],4)});
if(JSON.stringify(stats)!=='{"2":29320,"3":114400,"4":367458}')throw Error("counts");
const lower=[120,23,67,78,101,26,49,44];if(Math.min(...P.map((_,j)=>lower.reduce((s,a)=>s+D[a][j],0)))!==16)throw Error("lower");
```

## All other hosts

Bipartite smaller shore <=5: complete and direct mean <=14. A 6×9 bank that could cost 17 must be all balanced since max mean 17.1 and one unbalanced column loses >=11/30. The endpoint regularity gate applies since 0.1<delta_6/6. But total ones 27 is not divisible by six. Hence no such bank.

For general triangle-free hosts on 15 events the affine neighborhood bound is FAS <= (127/450)E+16/5. Below E=49 it is <17. A nonbipartite host with E>=49 must contain a shortest C5 and have at least 24 edges among the ten outsiders. Since the nonbipartite bound for ten vertices is 21, the outsider graph is K5,5 (full or one edge missing) or K4,6 full. For each, all ten contact masks on the C5 are nonempty independent subsets (total contact count >=19). Outside adjacency requires disjoint masks. These three canonical outside charts and labeled contact masks give 6,110 hosts at 49 edges and 310 at 50. Exact maximum independent-set insertion credit proves the worst upper bound is 961/60<17. Replay:
```js
const N=15,L=277200,credit=[[0,1],[1,2],[1,2],[3,4],[5,6],[25,24],[11,10],[77,60],[93,70],[837,560],[193,126],[2123,1260],[793,462],[10309,5544]].map(([a,b])=>L*a/b);
const pc=Array.from({length:1<<N},(_,x)=>x.toString(2).replace(/0/g,"").length),opts=[];for(let a=0;a<32;a++)if(pc[a]>=1&&!(a&((a<<1)|(a>>4))))opts.push(a);
let stats={},worst=0;
for(let [a,b,omit] of [[5,5,false],[5,5,true],[4,6,false]]){const adj=Array(N).fill(0),pa=Array(10).fill(0);function edge(i,j){adj[i]|=1<<j;adj[j]|=1<<i}for(let i=0;i<5;i++)edge(i,(i+1)%5);for(let i=0;i<a;i++)for(let j=a;j<10;j++)if(!omit||i||j!==a)edge(5+i,5+j);let Eout=a*b-(omit?1:0);
 function rec(i,c){if(c+2*(10-i)<44-Eout)return;if(i===10){let E=5+Eout+c;stats[E]=(stats[E]||0)+1;let w=adj.map(x=>credit[pc[x]]),best=0;function mw(S,s){best=Math.max(best,s);while(S){let bit=S&-S,j=31-Math.clz32(bit);S^=bit;mw(S&~adj[j],s+w[j]);}}mw((1<<N)-1,0);let B=E*L-2*best;worst=Math.max(worst,B);if(B>=34*L)throw Error("host");return}for(let m of opts){if(c+pc[m]+2*(9-i)<44-Eout)continue;let ok=true;for(let j=0;j<i;j++)if((adj[5+i]>>(5+j)&1)&&(m&pa[j])){ok=false;break}if(!ok)continue;pa[i]=m;for(let j=0;j<5;j++)if(m>>j&1)edge(j,5+i);rec(i+1,c+pc[m]);for(let j=0;j<5;j++)if(m>>j&1){adj[5+i]^=1<<j;adj[j]^=1<<(5+i)}}}rec(0,0)}
if(JSON.stringify(stats)!=='{"49":6110,"50":310}'||worst!==961*L/30)throw Error(JSON.stringify({stats,worst}));
```

Thus exact maximum FAS=16, legal excess 32. Local orientation paths only, not unrestricted #151.

## Three archives supplying the pair/defect viewpoint
- [GRH append-only imbalanced score width and deficit](https://github.com/eliottcassidy2000/math/blob/main/research/weil-grh-append-only-imbalanced-score-width-deficit.md): named row-score compensation forces an integer minimum width. The pair gate forces the exceptional degree to stay in its actual row, rather than averaging across all eight columns.
- [Paley 27 minority cubical torus](https://github.com/eliottcassidy2000/math/blob/main/research/hardy-paley27-minority-cubical-torus-and-liftable-symmetries.md): minority directions become a genuine marked coordinate system; here encoding 3/4 columns by minority triples similarly exposes the two opposite degree lists.
- [Moore-57 Petersen shell outer-pentagon conservation](https://github.com/eliottcassidy2000/math/blob/main/research/moore57-petersen-shell-outer-pentagon-conservation.md): the actual named contact masks across a marked core matter, rather than an unmarked count of pentagons. Our finite dense-host proof uses this same distinction, without assuming a Moore graph exists.
