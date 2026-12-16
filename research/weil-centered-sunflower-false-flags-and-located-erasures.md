# Sunflower flag decoding with both lies and located erasures

Extend the [sunflower read theorem](https://github.com/eliottcassidy2000/math/blob/0f6841ffb470bff853636ee1ef54ba03bbcde063/research/weil-centered-sunflower-lie-game-exact-read-cost.md) by allowing e queried reports to be erased at adversarially chosen times, with their locations known. An erased query counts as a read and cannot be repeated. There are at most t wrong **nonerased** reports. Keep m≥1 rivals with s shared difference coordinates and pairwise disjoint private petals. The exact feasibility threshold for each center/rival difference set is now D=2t+1+e. When feasible,
```
fixed      D + (m−1) max(0,D−s);
adaptive   D + (m−1) min(t+1,max(0,D−s)).
```
A located report erasure is an observer fault, not an additional lost CRT divisor.

## Proof

On a fixed bank each projected center/rival distance must be at least D: erasing up to e differing flags can leave two radius-t Hamming balls intersecting, and distance D prevents that. This also proves full-menu necessity for adaptive feasibility. Using as many physical core coordinates as possible proves sharpness for fixed reads.

For the adaptive upper bound use the fixed strategy if cheaper. Otherwise begin with the core, stopping if the answer is settled. Suppose it spends q erasures there and observes u ones and z zeros. The remaining nonerased lie budgets are h=t−u and j=t−z. Each petal has at least D−s=h+j+1+(e−q) physical coordinates, even before considering which subsequent reports get erased. Ignore erased replies and execute the no-erasure sequential-petal strategy. There are enough physical coordinates for every needed reply, and ignoring the erasures costs at most e reads across both stages. The count is at most D+(m−1)(t+1), as in the no-erasure proof with e added.

For a lower bound when s<D, provisionally erase the first e shared queries, give ones on the next t shared queries, and answer zero elsewhere. The center survives. Stop this initial adversary phase at the earlier of two events: all e shared erasures and all t shared ones have been delivered, or m−1 rivals are excluded. If the first event comes first (including a tie), continue with zeros; every rival then needs D queried differences for exclusion, requiring the fixed bound. If selecting the second event, the initial core has given only shared erasures and ones. Excluding m−1 rivals used at least t+1 truthful zeros in each of their disjoint petals, all outside the last rival's difference set. On that last difference set deliver any remaining erasures and then any remaining ones in the center's lie budget, then give zeros. Everywhere else continue with zeros. The last pair stays possible until D differences have been queried, including e erased differences. This gives the other lower bound D+(m−1)(t+1). Outside s<D the single-pair argument suffices. When t or e is zero the events are interpreted as satisfied immediately if their quota is zero.

## The six-read Gilbreath profile

The [named six-read profile](https://github.com/eliottcassidy2000/math/blob/add54c75c7f6fc5643f43787a1ccfb4b72ab668f/research/gilbreath-centered-two-rival-false-flags-closed-form.md) has s=4 and petal sizes 2,4. With t=2 this gives 6 reads at e=0, 8 at e=1, and impossibility at e=2 because the shorter difference set has just six flags. Thus the same profile attains the [published mixed-fault eight-read frontier](https://github.com/eliottcassidy2000/math/blob/665576110c0afdb183f50e2073a28238431c183c/research/gilbreath-shift-fifteen-false-flags-and-located-report-erasures.md) by a direct formula. This does not assume any prime endpoints occur. At e=1 every minimum fixed bank uses the four shared flags, both short-petal flags, and two of the four long-petal flags, giving exactly six banks on this profile.

```js
function exact(s,P,t,e){
 const L=2*t+1+e;if(P.some(p=>p+s<L))return Infinity;
 const mem=new Map();
 function go(A,h,e){
  if(h[0]<0||h.slice(1).every(v=>v<0))return 0;
  const k=A.join()+'/'+h.join()+'/'+e;if(mem.has(k))return mem.get(k);
  let r=Infinity;
  for(let i=0;i<A.length;i++)if(A[i]){
   const B=A.slice();B[i]--;
   const one=h.map((v,j)=>Math.max(-1,v-Number(!(j>0&&(i===0||i===j)))));
   const zero=h.map((v,j)=>Math.max(-1,v-Number(j>0&&(i===0||i===j))));
   let a=Math.max(go(B,one,e),go(B,zero,e));
   if(e)a=Math.max(a,go(B,h,e-1));r=Math.min(r,1+a);
  }
  mem.set(k,r);return r;
 }
 return go([s,...P],Array(P.length+1).fill(t),e);
}
let count=0;
for(let m=1;m<=3;m++)for(let t=0;t<=2;t++)for(let e=0;e<=2;e++)for(let s=0;s<=2*t+2+e;s++){
 const D=2*t+1+e,b=Math.max(0,D-s),f=D+(m-1)*Math.min(t+1,b);
 const L=Array(m).fill(0);
 function v(i){if(i===m){if(exact(s,L,t,e)!==(L.every(p=>p+s>=D)?f:Infinity))throw Error([m,t,e,s,L]);count++;return;}
 for(let p=Math.max(0,b-1);p<=b+1;p++){L[i]=p;v(i+1);}}
 v(0);
}
if(count<500)throw Error(count);

```
