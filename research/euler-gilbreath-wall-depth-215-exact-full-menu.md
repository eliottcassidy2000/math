# Charge 215 is optimal for the whole 53-site Gilbreath wall menu

The [full-panel 215 witness](https://github.com/eliottcassidy2000/math/blob/11c6c21d76fed9ce156b2bb293a281abbe809609/research/gilbreath-wall-depth-charge-215-and-menu-floor-210.md) is optimal not just on its 27 active coordinates, but on all 53 prescribed sites with their individual ceilings. A pair of monotone screens rules out every charge through 214 already by wall row 32.

Let f be the independently necessary schedule of charge 207. Raising **every** entry of f by up to three, clipped to its ceiling, still fails at wall row 29. Any passing schedule of charge at most 214 must therefore put at least four units at exactly one site. For a given total extra spend e≤7, its distinguished site can be temporarily raised by e, and all others by up to three. If this upper schedule fails at row 29, no feasible allocation on that branch will pass. This leaves only two, three, four, and five possible sites at e=4,5,6,7 respectively.

For each surviving branch, spend four at its distinguished site and recursively allocate the rest in nondecreasing index order. At a recursion node with r units left, grant up to r units separately to every not-yet-closed coordinate. This dominates every completion. Every branch is rejected by this screen at row 32, including the leaves with r=0. A successful schedule with e≤3 is already ruled out by the first simultaneous screen. The existing 215 schedule certifies all later walls on the measured panel, closing the exact menu optimization.

Replay: use the [existing depth-budget code](https://github.com/eliottcassidy2000/math/blob/0c84a6e95cfef45a2b8721aed812746d4811ee21/04-computation/gilbreath-wall-separate-depth-budget-replay.js). On a successful memo hit, return when t===target before continuing (otherwise a repeated successful target can advance one row past its allocated triangle). Replace the final search loops with:
~~~js

const xs=floor.map((a,i)=>Mcap(i)>=1?i:-1).filter(i=>i>=0);
function Mcap(i){return MENU[i][2]-floor[i][2];}
const generous=floor.map(([t,i,d],j)=>[t,i,d+Math.min(3,Mcap(j))]);
if(check(generous,29).fail!==29)throw Error("three-spread screen");
let counts=[];
for(let e=4;e<=7;e++){
 let n=0,branches=[];
 for(const j of xs)if(Mcap(j)>=4){
  const top=generous.map(x=>x.slice());top[j][2]=floor[j][2]+Math.min(e,Mcap(j));
  if(check(top,29).fail)continue;
  branches.push(j);
  const A=floor.map(x=>x.slice());A[j][2]+=4;
  function go(k,r){
   const upper=A.map(([t,i,d],j)=>[t,i,d]);for(let h=k;h<xs.length;h++){const l=xs[h];upper[l][2]=Math.min(MENU[l][2],A[l][2]+r);}if(check(upper,32).fail)return;if(!r){n++;if(!check(A,81).fail)throw Error("counterexample "+JSON.stringify(A));return;}
   for(let h=k;h<xs.length;h++){const l=xs[h];if(A[l][2]>=MENU[l][2])continue;
    A[l][2]++;go(h,r-1);A[l][2]--;}
  }
  go(0,e-4);
 }
 counts.push([e,n,branches.map(j=>floor[j].slice(0,2))]);
}
if(counts.map(x=>x[1]).join()!=="0,0,0,0"||counts.map(x=>x[2].length).join()!=="2,3,4,5")throw Error(JSON.stringify(counts));
console.log(counts);

~~~
The minimum is specific to the stated depth observer, its measured 15 colored rows, cap 36 and the prescribed menu; there is no claim about arbitrary read schedules or infinite prime gaps.