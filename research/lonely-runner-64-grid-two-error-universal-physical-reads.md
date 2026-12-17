# Two wrong physical counts on the 64-grid: 26–27 reads

In the [16-coordinate phase state on the 64-grid](https://github.com/eliottcassidy2000/math/blob/b3b68263f9dad67290c29cc33348c3f7a95d0d74/research/lonely-runner-64-grid-optimal-one-error-universal-physical-reads.md), **27 fixed physical probes** recover the entire state with two arbitrary wrong counts, over the integers or any modulus. They also tolerate any four flagged erasures. No such bank can have fewer than **26** probes. The existence of a physical universal 26-bank remains open in this calculation. All 27 probes have degree at most three and their physical rows are distinct.

## The 27-read upper bound

Start with the known sixteen physical unimodular reads. The eleven further rows are the guard tuples listed in the replay. In the coordinates read by the first sixteen rows, the matrix is [I;E]. Deleting any four rows leaves k missing identity coordinates and 4−k missing extra rows. Retain the other columns only after using the surviving identity reads. Every such k-column block of E has maximal minors of gcd one, so has an integer left inverse. There are 17,220 nontrivial checks and 330 cases with all sixteen identity reads surviving, for `binom(27,4)=17,550` total.

If two candidate states agree with the observation except at two positions each, their words can disagree in at most four positions. The exact deletion test forces equality over Z and every Z/MZ. This gives a finite decoder by trying each pair of missing replies, recovering a state from the remaining equations, and keeping the unique result that agrees outside at most two places. It uses no reread. The [marked-lattice atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/cards/kaczynski-observation-gluing-atlas.md) makes the important distinction here: for each actual erasure pattern the gcd of all surviving maximal minors, not just rational or binary rank, certifies recovery at arbitrary modulus.

## The 26-read lower bound

Over F₂ the image of a working bank is a dimension-16 binary linear code of distance at least five. A [known coding-theory bound](https://www.codetables.de/BKLC/BKLC.php?k=16&n=25&q=2) excludes length 25: shorten one nonconstant coordinate of a hypothetical [25,16,5] code to [24,15,≥5], then extend by parity to an even [25,15,≥6], contrary to [Simonis's theorem](https://doi.org/10.1109/TIT.1987.1057263). A shorter bank could be padded by zero coordinates and is excluded too. The [abstract length-26 binary code exists](https://www.codetables.de/BKLC/BKLC.php?k=16&n=26&q=2), which does not supply physical 64-grid rows or integer erasure inverses.

## Exact replay

```js
const L=[[3,7],[13,27],[19,29],[1,7,15],[21,27,31],[13,21],[3,19,21],[9,11,17],[5,9,31],[7,9,29],[17,21,25]];

const B=[[],[1,3,5],[5],[1,5],[25],[1,25],[61],[1,61],[3,5],[1,49],[53],[1,53],[9],[1,9],[45],[1,45]];
const row=g=>Array.from({length:16},(_,i)=>Number(g.every(u=>{const r=u*(2*i+1)%64;return r>16&&r<48;})));
const Q=B.map((b,i)=>[...row(b),...Array.from({length:16},(_,j)=>+(j===i))]);
for(let k=0;k<16;k++){
 let i=k;while(Math.abs(Q[i][k])!==1&&i<15)i++;if(Math.abs(Q[i][k])!==1)throw Error("pivot");
 [Q[k],Q[i]]=[Q[i],Q[k]];if(Q[k][k]<0)Q[k]=Q[k].map(x=>-x);
 for(let r=0;r<16;r++)if(r!==k&&Q[r][k]){const a=Q[r][k];Q[r]=Q[r].map((x,j)=>x-a*Q[k][j]);}
}
function phys(g){const r=row(g);return Array.from({length:16},(_,j)=>r.reduce((s,x,i)=>s+x*Q[i][16+j],0));}
function subsets(n,k,i=0){if(k===0)return [[]];return Array.from({length:Math.max(0,n-i-k+1)},(_,j)=>j+i).flatMap(v=>subsets(n,k-1,v+1).map(a=>[v,...a]));}
function det(a){if(!a.length)return 1;return a[0].reduce((s,x,j)=>s+(j%2?-1:1)*x*det(a.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);}
const gcd=(a,b)=>b?gcd(b,a%b):Math.abs(a);
function check(extra,cap=Infinity) {
 const E=extra.map(phys),n=E.length;let fails=[],tests=0;
 for(let k=1;k<=4;k++){
  const S=subsets(n,k),U=subsets(n,4-k);
  for(const I of subsets(16,k)){
   const Z=S.map(J=>det(J.map(j=>I.map(i=>E[j][i]))));
   for(const drop of U){
    let g=0;
    for(let j=0;j<S.length&&g!==1;j++)if(Z[j]&&S[j].every(a=>!drop.includes(a)))g=gcd(g,Z[j]);
    tests++;if(g!==1){fails.push({I,drop,g});if(fails.length>=cap)return {tests,fails};}
   }
  }
 }return {tests,fails};
}

if(new Set([...B,...L].map(g=>row(g).join(""))).size!==27)throw Error("repeated physical row");
const max=Math.max(...L.flatMap(g=>phys(g).map(Math.abs)));
if(24*max**4>=Number.MAX_SAFE_INTEGER)throw Error("integer determinant range");
const {tests,fails}=check(L);
if(tests!==17220||fails.length)throw Error(JSON.stringify({tests,fails}));
```

This is an exact robust observation result on the fixed grid, not a solution of Lonely Runner.
