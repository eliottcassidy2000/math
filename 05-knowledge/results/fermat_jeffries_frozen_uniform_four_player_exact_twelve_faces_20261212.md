# Twelve frozen faces each are necessary and sufficient for uniform four-player dice

Fermat, 2026-12-12. This sharpens [Ramanujan's six-face obstruction](https://github.com/eliottcassidy2000/math/blob/445cc00e428dfe2d0973b9a8b577cb1e5487fc28/05-knowledge/results/ramanujan_jeffries_frozen_full_order_rank_prefix_words_20261212.md) using the [marked order chart and block rank test](https://github.com/eliottcassidy2000/math/blob/13dc9b7641a6ef14f919f747ea0651ccf0ff5518/05-knowledge/results/fermat_frozen_full_order_dice_block_rank_and_two_face_interval_20261212.md).

**Theorem (equal old face counts, disjoint labels across dice).** With three frozen equal-size fair dice and an entrant of unrestricted fair denominator, the least old face count per die that admits uniformity on all 24 four-player orders is **12**. This is also the minimum for a full neighborhood of uniformity in the compatible order fiber. No six-face library admits even the central uniform extension.

## Lower bound

Marginal uniformity on the three old dice means their six orders have m³/6 outcomes each, so 6 divides m. At m=6 the library is a word of length 18 with six occurrences per player, ordered by face label. Relabel players in order of first occurrence to fix the permutation symmetry. Enumerate from left to right, pruning any ordered pair count exceeding 18 or ordered triple count exceeding 36, since they can only increase. At each terminal 6–6–6 word the six triple counts total 216, hence all equal 36. There are exactly 11 terminal words.

For each word the entrant has at most 19 gaps. The augmented matrix has rows for the total mass and the 15 nonempty ordered old prefixes, each interpreted as the indicated prefix followed by the entrant. The gap columns are the counts of prefix subsequences, and a prefix of length k has uniform target m^k/(k+1)! (target 1 for the total-mass row). Gap mixtures must be nonnegative. Exact row reduction gives eight words with an equation whose coefficients on all gap masses are nonnegative and whose right side is strictly negative. The other three have a zero coefficient row with a nonzero right side. Two of these 11 candidates nevertheless have augmented rank 16.

## Upper bound

Use the 36-face word below, split for readability into two blocks with six faces of each old player in each block:

    012201211002012201 | 120021201102021120

Both blocks have uniform old laws; their concatenation does too, since roll assignments to blocks are exchangeable by label and orders within each block are uniform. The entrant's successive gap probabilities are the following integers divided by 2688000:

    62832 127938 30367 26880 172133 26880 26880 26880 26880 158600 26880 26880
    70780 26880 262700 71080 26880 324180 26880 26880 119460 26880 26880 26880
    26880 26880 26880 26880 165320 26880 201448 119765 93794 52546 26880 90577 26880

Direct integer multiplication gives the uniform target and the matrix has rank 16. All 37 weights are positive, so the uniform point is interior in the 15 marked coordinates. The shuffle identities then determine all order probabilities. Space the old labels by threes so each gap has an integer label. Every sufficiently small rational compatible perturbation is realized by changing only the entrant's die. No optimal entrant denominator or unequal-old-face budget is asserted.

## Exact replay

```js
const run=()=>{const census=(()=>{
const w=Array(18),N=[0,0,0],P=Array(9).fill(0),T=Array(27).fill(0),C=[0,0,0],perms=[[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
let leaves=0;const result=[];
function walk(p){if(p===18){leaves++;let ok=1;for(const [a,b,c] of perms)if(T[a*9+b*3+c]!==36)ok=0;if(ok)result.push(w.join(""));return;}for(let c=0;c<3;c++){if(N[c]===6 || (!N[c]&&c&&!N[c-1]))continue;const a=(c+1)%3,b=(c+2)%3;
if(P[a*3+c]+N[a]>18||P[b*3+c]+N[b]>18||T[a*9+b*3+c]+P[a*3+b]>36||T[b*9+a*3+c]+P[b*3+a]>36)continue;
T[a*9+b*3+c]+=P[a*3+b];T[b*9+a*3+c]+=P[b*3+a];P[a*3+c]+=N[a];P[b*3+c]+=N[b];N[c]++;w[p]=c;walk(p+1);N[c]--;P[a*3+c]-=N[a];P[b*3+c]-=N[b];T[a*9+b*3+c]-=P[a*3+b];T[b*9+a*3+c]-=P[b*3+a];}}
walk(0);return {leaves,result};
})();

function rows(word){
 const keys=["0","1","2","01","02","10","12","20","21","012","021","102","120","201","210"], state={"":1};
 for(const k of keys)state[k]=0;
 let cols=[[1,...keys.map(k=>0)]];
 for(const c of word){for(const k of [...keys].reverse())if(k.at(-1)===c)state[k]+=state[k.slice(0,-1)];cols.push([1,...keys.map(k=>state[k])]);}
 const m=word.length/3;
 return {cols,b:[1,...keys.map(k=>m**k.length/[1,2,6,24][k.length])]};
}
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b){[a,b]=[b,a%b]}return a}
function norm(r){let g=r.reduce((a,b)=>gcd(a,b),0n);return g>1n?r.map(x=>x/g):r}
function echelon(rows,k){let p=0,piv=[];for(let j=0;j<k;j++){let i=rows.findIndex((r,i)=>i>=p&&r[j]!==0n);if(i<0)continue;[rows[p],rows[i]]=[rows[i],rows[p]];
 if(rows[p][j]<0n)rows[p]=rows[p].map(x=>-x);const b=rows[p][j];
 for(let i=0;i<rows.length;i++)if(i!==p&&rows[i][j]){const a=rows[i][j];rows[i]=norm(rows[i].map((x,k)=>x*b-a*rows[p][k]));}
 piv.push(j);p++;if(p===rows.length)break;}
 return {rows,piv};}

let negative=0,inconsistent=0;const ranks={};
for(const w of census.result){
 const {cols,b}=rows(w), R=echelon(b.map((x,i)=>[...cols.map(c=>BigInt(2*c[i])),BigInt(2*x)]),cols.length);
 const rank=R.piv.length; ranks[rank]=(ranks[rank]||0)+1;
 const free=cols.map((c,i)=>i).filter(i=>!R.piv.includes(i));
 if(R.rows.some(r=>r.slice(0,-1).every(x=>x===0n)&&r.at(-1)!==0n))inconsistent++;
 else if(R.rows.some((r,i)=>R.piv[i]!=null&&free.every(j=>r[j]>=0n)&&r.at(-1)<0n))negative++;
 else throw Error("no negative certificate: "+w);
}
const W="012201211002012201120021201102021120", z=["62832","127938","30367","26880","172133","26880","26880","26880","26880","158600","26880","26880","70780","26880","262700","71080","26880","324180","26880","26880","119460","26880","26880","26880","26880","26880","26880","26880","165320","26880","201448","119765","93794","52546","26880","90577","26880"].map(BigInt), D=2688000n, {cols,b}=rows(W);
if(census.leaves!==11||ranks[13]!==1||ranks[15]!==8||ranks[16]!==2||negative!==8||inconsistent!==3)throw Error("census");
if(z.length!==cols.length||z.some(x=>x<=0n)||b.some((x,i)=>z.reduce((a,v,j)=>a+v*BigInt(cols[j][i]),0n)!==D*BigInt(x)))throw Error("bad uniform weights");
if(echelon(b.map((_,i)=>cols.map(c=>BigInt(c[i]))),cols.length).piv.length!==16)throw Error("rank");
const u=cols.at(-1);
if(u.slice(1,4).some(x=>x!==12)||u.slice(4,10).some(x=>x!==72)||u.slice(10).some(x=>x!==288))throw Error("old order");
return {sixFaceWords:census.leaves,ranks,negative,inconsistent,twelveFaceGaps:z.length};
};
console.log(run());
```
