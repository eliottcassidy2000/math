# Thirteen triangle-free spoke events have sharp excess 22

The next value after [Hadamard's twelve-event ceiling of 20](https://github.com/eliottcassidy2000/math/commit/0eb7f27dab93d38a9164e86c7c4513521ee6d9eb) is exactly 22. A 6-by-7 bank with masks [7,7,25,25,42,42,52] has feedback cost 11. The following upper bound covers all orientations on all triangle-free hosts with at most 13 events.

The bipartite cases with smaller shore ≤4 are bounded by the four-row tariff for 4-by-9, or the smaller-row tariffs. The 5-by-8 case has cost at most floor(40·7/24)=11 by the weighted tariff. In the 6-by-7 case, mean cost ≥12 forces scaled deficit at most 39 from 7·57, where column deficits for weights 0..6 are 57,32,11,0,11,32,57. Thus the counts of weight-2/4 and weight-1/5 columns respectively are among (0,0),(1,0),(2,0),(3,0),(0,1). Permute rows and globally complement if necessary to send one column of the exceptional type to a fixed mask (or any balanced column in the first case), then enumerate unordered remaining columns of each type. Every one of the 5,923,995 resulting enumerated lists has a cut order of cost at most 11. The symmetry is legitimate because reversing the row order while complementing all columns preserves costs.

For nonbipartite hosts use the affine independent-neighborhood insertion bound from the previous rungs: the feedback cost is ≤(1/2−49/195)E+16/5, below 12 if E≤33. The affine degree credit remains valid for degree 12 by the exact tariff. A shortest odd cycle of length at least 7 gives at most 28 edges on these 13 vertices by the two-neighbor and Mantel bound. For a pentagon the eight outsider contact masks must each be independent on the pentagon; outside edges join disjoint masks and form a triangle-free graph. For E≥34 the exact host replay checks every such presentation. All have a sufficiently heavy independent set to make feedback cost <12, without testing orientations. The exact triangle-free star dictionary doubles the feedback cost to obtain the excess.

```js
{
const pop=x=>x.toString(2).replaceAll("0","").length;
let P=[];function perm(a,b){if(!b.length)P.push(a);else for(let x of b)perm([...a,x],b.filter(y=>x!==y))}
perm([],[0,1,2,3,4,5]);
let D=Array.from({length:64},(_,x)=>P.map(o=>{let s=0,h=0;for(let i of o){s+=x>>i&1?1:-1;h=Math.max(h,s)}return pop(x)-h}));
const banks=[3,2,1].map(k=>Array.from({length:64},(_,i)=>i).filter(x=>pop(x)===k||pop(x)===6-k));
let tested=0;
function go(B,g,left,min,q){
 if(g===3){
  tested++;
  for(let j=0;j<720;j++){let s=0;for(let x of B)s+=D[x][j];if(s<=11)return;}
  throw Error("cost 12: "+B);
 }
 if(!left){go(B,g+1,q[g+1]??0,0,q);return}
 for(let j=min;j<banks[g].length;j++){B.push(banks[g][j]);go(B,g,left-1,j,q);B.pop()}
}
for(let [u,v] of [[0,0],[1,0],[2,0],[3,0],[0,1]]){
 let q=[7-u-v,u,v],g=v?2:u?1:0;
 // By global complement take the exceptional anchor at the lower weight.
 // A row permutation moves it to the first mask at that weight.
 q[g]--;
 go([banks[g][0]],0,q[0],0,q);
}
if(Math.min(...P.map((_,j)=>[7,7,25,25,42,42,52].reduce((s,x)=>s+D[x][j],0)))!==11)throw Error("lower");
if(tested!==5923995)throw Error('bank count');
}
{
const w=[[1,2],[1,2],[1,4],[1,4],[5,24],[5,24],[11,60],[11,60],[93,560],[93,560],[193,1260],[193,1260],[793,5544]].map(([a,b],d)=>277200*a*d/b);
const pop=x=>x.toString(2).split("1").length-1;
let opts=Array.from({length:32},(_,i)=>i).filter(i=>!(i&((i<<1)|(i>>4))));
let C=Array.from({length:13},(_,i)=>i<5?(1<<((i+1)%5))|(1<<((i+4)%5)):0);
let totals={};
function rows(L,start,k){
 if(L.length<8){for(let j=start;j<opts.length;j++)rows([...L,opts[j]],j,k+pop(opts[j]));return}
 if(5+k+16<34)return;
 let pairs=[];for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if(!(L[i]&L[j]))pairs.push([i,j]);
 if(5+k+pairs.length<34)return;
 for(let i=0;i<8;i++){C[5+i]=L[i];for(let j=0;j<5;j++)if(L[i]>>j&1)C[j]|=1<<(5+i)}
 let T=Array(8).fill(0);
 function edges(i,b){
  if(5+k+b+pairs.length-i<34)return;
  if(i<pairs.length){
   edges(i+1,b);let [x,y]=pairs[i];
   if(!(T[x]&T[y])){T[x]^=1<<y;T[y]^=1<<x;edges(i+1,b+1);T[x]^=1<<y;T[y]^=1<<x;}return;
  }
  let E=5+k+b;totals[E]=(totals[E]??0)+1;
  const B=C.map((v,j)=>j<5?v:v|(T[j-5]<<5)),W=B.map(x=>w[pop(x)]);
  let mx=0;function indep(c,z){mx=Math.max(mx,z);while(c){let bit=c&-c,j=31-Math.clz32(bit);c^=bit;indep(c&~B[j],z+W[j]);}}
  indep(8191,0);
  if(E*138600-mx>=12*277200) totals.bad=(totals.bad??0)+1;
 }
 edges(0,0);for(let j=0;j<5;j++)C[j]&=31;
}
rows([],0,0);

if(JSON.stringify(totals)!=='{"34":35905,"35":5015,"36":455,"37":20}')throw Error('pentagon count');
}
```

Archive: [column multiset compression](https://github.com/eliottcassidy2000/math/commit/735e1ab0c16a6bcdc5e2ce257bba337aebf3454c), [Petersen odd-cycle selector](https://github.com/eliottcassidy2000/math/commit/b0c7b040903772352cb1ac65f6831f0a0d4fb994), and [named matrix Hamilton inverse](https://github.com/eliottcassidy2000/math/commit/fa2b75970b49c6d8d8a14498de006e6121cf2810). Local triangle-free orientation repair only; the global Erdős problem remains open.
