# The eleven-clean-pair Moore switch profile is excluded

The [eleven-type classification](heraclitus_moore57_eleven_pair_screen_half_exclusion_20261211.md) left only the integral matching transfer with no unclean singletons. An exact local-support screen excludes that final branch too. In the six-unit-high 289-switch profile of the **conditional Gewirtz matching-bank model**, there are therefore at most **ten** distinct clean pair types. This does not rule out ten or fewer, the five-high profile, or an unrestricted Moore-57 graph.

## The state space is a necessary relaxation

Number high vertices 0,…,5, matched as (0,1),(2,3),(4,5), and take (0,2) to be the deleted cross pair. Select one clean low anchor y_e per surviving cross edge e. For an unclean low x record the high type P, the signed transfer D=PM−R, and the subset S of selected anchors adjacent to x. Put k=|P|, ℓ=ΣD_i=Σ_z F_xz. All true states satisfy:

* k≥2 by the preceding singleton exclusion. Nonnegativity of R gives D_i≤1_(i'∈P). The read vector a_e=D_i+D_j on each anchor edge e={i,j} equals (FL e_(y_e))_x, so it is nonnegative. Every high belongs to a selected edge, hence D_i≥−1. Also a_e≤2.
* 1≤ℓ≤min(k,floor((2k+2)/3)). Indeed a remote low (empty high type) is clean with R=0, and the clean-column identity gives FL e_y=0 there. Thus it cannot be a low neighbor of an unclean low, by nonnegativity and symmetry of F. Summing the rectangular identity yields (LP1)_x=k+12−Σ_(i∈P)deg_H(i)−3ℓ. All 10−k low neighbors of x have nonempty high type, forcing the cap.
* S contains only edges disjoint from P, and the number of edges in S containing i is at most 3R_i+2−2·1_(i∈P), by LP=3R−PH−2P+2J. Dropping the nonnegative PH term permits either choice of the deleted high edge.
* The multiset of signatures of defect mates, counting mate z exactly F_xz times, has ℓ entries and sums coordinatewise to a. A compatible mate must in turn have a read vector whose support contains S, since it receives at least one contribution from x.

Enumerate all states satisfying the first three rules. For the fourth, iteratively delete states that cannot assemble their read vector from currently available reciprocal signatures. This is an overapproximation: it allows unlimited repetitions of any available signature and only checks local consistency. It cannot delete an actual state's type, by induction, since its actual defect mates provide admissible signatures at each pass.

To test a putative F-positive edge between two surviving states, reserve the other state's signature once at each endpoint and check the remainder. In the final list the anchor (3,4) has **no** possible F-positive pair of neighbors, even under this relaxation.

## The anchor cannot have zero defect

At a clean anchor y the quadratic identity gives
```
e_y^T L F L e_y = P_y G P_y^T,
G = Z_H + 3M² − HM − MH − 2M .
```
Each relevant diagonal of G is at least 1+3−2=2. For the cross edge (3,4), M is zero off diagonal there, and HM+MH is zero too: H can only have matching edges and the deleted cross edge (0,2), neither of which connects 3 to the partner of 4 or the partner of 3 to 4. The cross entries of Z_H are nonnegative. Thus this y must see at least four ordered defect units among its neighbors, contrary to the screen.

## Exact replay

A signature is a bit mask on the eleven anchor edges. The pair (one,two) stores the support of the remaining positive read counts and the support of the remaining count-two entries. Removing signature s contained in one maps these to ((one XOR s) OR (s AND two), two XOR (s AND two)). To test a remaining multiset it suffices to try signatures covering the first still-uncovered edge, since order does not matter.

~~~js
const E=[];
for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)
 if((i>>1)!==(j>>1)&&!(i===0&&j===2))E.push((1<<i)|(1<<j));
const pop=x=>{let n=0;while(x){x&=x-1;n++}return n};
let states=[];
for(let P=0;P<64;P++){
 const k=pop(P);if(k<2)continue;
 const W=((P&21)<<1)|((P&42)>>1);
 const allowed=E.reduce((a,e,j)=>a|((e&P)?0:1<<j),0),D=[];
 function gen(i,l){
  if(i<6){for(let d=-1;d<=(W>>i&1);d++){D[i]=d;gen(i+1,l+d)}return}
  if(l<1||l>Math.min(k,Math.floor((2*k+2)/3)))return;
  const a=E.map(e=>D.reduce((v,d,j)=>v+((e>>j&1)?d:0),0));
  if(a.some(v=>v<0||v>2))return;
  const one=a.reduce((u,v,j)=>u|(v?1<<j:0),0);
  const two=a.reduce((u,v,j)=>u|(v===2?1<<j:0),0);
  const cap=D.map((d,j)=>3*((W>>j&1)-d)+2-2*(P>>j&1));
  if(cap.some(v=>v<0))return;
  for(let S=allowed;;S=(S-1)&allowed){
   if(cap.every((v,i)=>E.reduce((sum,e,j)=>sum+((S>>j&1)&&(e>>i&1)?1:0),0)<=v))
    states.push({P,S,l,one,two});
   if(!S)break;
  }
 }
 gen(0,0);
}
const counts=[states.length];
function setup(X){
 const by=new Map;
 for(const x of X){if(!by.has(x.S))by.set(x.S,new Set);by.get(x.S).add(x.one);}
 return x=>{
  const possible=[];
  for(let m=x.one;;m=(m-1)&x.one){
   if(by.has(m)&&[...by.get(m)].some(v=>(v&x.S)===x.S))possible.push(m);
   if(!m)break;
  }
  const memo=new Map;
  function fill(l,one,two){
   if(!l)return !one;
   if(!one)return possible.includes(0);
   const key=l*4194304+one*2048+two;
   if(memo.has(key))return memo.get(key);
   const bit=one&-one;
   for(const m of possible)if((m&bit)&&(m&one)===m)
    if(fill(l-1,(one^m)|(m&two),two^(m&two))){memo.set(key,true);return true;}
   memo.set(key,false);return false;
  }
  return {fits:fill(x.l,x.one,x.two),
          mates:new Set(possible.filter(m=>fill(x.l-1,(x.one^m)|(m&x.two),x.two^(m&x.two))))};
 };
}
for(;;){
 const test=setup(states),next=states.filter(x=>test(x).fits);
 counts.push(next.length);
 if(next.length===states.length)break;
 states=next;
}
if(counts.join()!=="2200,824,245,199,199")throw Error(counts);
const test=setup(states),mates=states.map(x=>test(x).mates);
const hits=Array(11).fill(0);
for(let i=0;i<states.length;i++)for(let j=0;j<states.length;j++){
 if(!mates[i].has(states[j].S)||!mates[j].has(states[i].S))continue;
 const both=states[i].S&states[j].S;
 for(let k=0;k<11;k++)if(both>>k&1)hits[k]++;
}
if(hits.join()!=="0,1,1,0,0,0,0,1,1,0,0")throw Error(hits);
if(hits[E.indexOf((1<<3)|(1<<4))])throw Error("anchor obstruction failed");
~~~
