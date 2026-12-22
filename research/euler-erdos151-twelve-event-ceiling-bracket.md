# At twelve events the repair excess jumps to at least twenty

After the [grid-first independent replay of the eleven-event plateau](https://github.com/eliottcassidy2000/math/commit/88c0c69c16bfd02b4bf9bb7d77cbe70cc562ab30), the twelve-event triangle-free star maximum is either 20 or 22. Moreover 22 is possible only if a full 6×6 precedence board has feedback cost 11; there are no residual nonbipartite candidates.

A 6×6 board with column masks 42,21,38,11,28,49 has cost exactly 10, by the 720 row orders; its cost histogram for values 10 through 14 is [72,336,264,48,2]. The axis events can all switch in one sector, so the exact star dictionary makes this a 20-flip excess witness.

For the upper bound, any bipartite sector with smaller shore ≤4 completes inside K4,8 or has the smaller one-, two-, or three-row tariff. A 5×7 board costs at most floor(35·7/24)=10 by the sharp weighted tariff. The 6×6 bound is floor(36·19/60)=11. Missing arcs within the 6×6 shape can be filled arbitrarily to get the same upper bound, and the full-board maximum dominates all its subboards.

For the nonbipartite case, neighborhood insertion and the degree credit 49d/30−16/5 remain valid through degree 11, giving FAS≤(1/2−49/180)E+16/5<10 for E≤29. A shortest odd cycle of length q≥7 gives E≤q+2(12−q)+floor((12−q)²/4)≤23, by the same two-contact argument as at eleven. Thus a dense counterexample must contain an induced pentagon. The seven outsider masks and triangle-free outside graph suffice to check all remaining hosts. There are 585 and 35 presentations at densities 30 and 31; no other E≥30 arise. All pass independent weighted insertion with bound <10, without examining orientations.

```js
const w=[[1,2],[1,2],[1,4],[1,4],[5,24],[5,24],[11,60],[11,60],[93,560],[93,560],[193,1260],[193,1260]].map(([a,b],d)=>25200*a*d/b);
const pop=x=>x.toString(2).split("1").length-1;
let opts=Array.from({length:32},(_,i)=>i).filter(i=>!(i&((i<<1)|(i>>4))));
let C=Array.from({length:12},(_,i)=>i<5?(1<<((i+1)%5))|(1<<((i+4)%5)):0);
let totals={};
function rows(L,start,k){
 if(L.length<7){for(let j=start;j<opts.length;j++)rows([...L,opts[j]],j,k+pop(opts[j]));return}
 if(5+k+12<30)return;
 let pairs=[];for(let i=0;i<7;i++)for(let j=i+1;j<7;j++)if(!(L[i]&L[j]))pairs.push([i,j]);
 if(5+k+pairs.length<30)return;
 for(let i=0;i<7;i++){C[5+i]=L[i];for(let j=0;j<5;j++)if(L[i]>>j&1)C[j]|=1<<(5+i)}
 let T=Array(7).fill(0);
 function edges(i,b){
  if(5+k+b+pairs.length-i<30)return;
  if(i<pairs.length){
   edges(i+1,b);let [x,y]=pairs[i];
   if(!(T[x]&T[y])){T[x]^=1<<y;T[y]^=1<<x;edges(i+1,b+1);T[x]^=1<<y;T[y]^=1<<x;}return;
  }
  let E=5+k+b;totals[E]=(totals[E]??0)+1;
  const B=C.map((v,j)=>j<5?v:v|(T[j-5]<<5)),W=B.map(x=>w[pop(x)]);
  let mx=0;function indep(c,z){mx=Math.max(mx,z);while(c){let bit=c&-c,j=31-Math.clz32(bit);c^=bit;indep(c&~B[j],z+W[j]);}}
  indep(4095,0);
  if(E*12600-mx>=10*25200) totals.bad=(totals.bad??0)+1;
 }
 edges(0,0);for(let j=0;j<5;j++)C[j]&=31;
}
rows([],0,0);

if(JSON.stringify(totals)!=='{"30":585,"31":35}')throw Error("dense certificate");
const P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>y!==x))}
perm([],[0,1,2,3,4,5]);
const hist={};for(const o of P){
 const q=[42,21,38,11,28,49].reduce((z,w)=>{
  let s=0,m=0;for(let i of o){s+=(w>>i&1)?1:-1;m=Math.max(m,s);}
  return z+pop(w)-m;
 },0);
 hist[q]=(hist[q]??0)+1;
}
if(JSON.stringify(hist)!=='{"10":72,"11":336,"12":264,"13":48,"14":2}')throw Error("lower witness");
```

Archive routes: [column-bank multisets](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c), [one-odd-cycle physical selector](https://github.com/eliottcassidy2000/math/commit/b0c7b040903772352cb1ac65f6831f0a0d4fb994), and [named matrix Hamilton inverse](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810). No implication of unrestricted Erdős #151.
