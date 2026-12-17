# Over F9, the genuine rank-two Frobenius test needs eight probes

The [Fano-complement theorem](https://github.com/eliottcassidy2000/math/blob/388c768ba3d7e01a47d97fbdcc97d38080f26745/research/shtuka-rank-two-frobenius-probes-fano-complement-budget.md) gives three clean probes over F4. In the same marked comparison on F9³, the exact clean cost is **eight**, not the incidence lower bound of five. This is a finite rank-comparison test, not absolute descent.

Let x be the annihilator of the input plane. A rank-two probe with row span L reads whether x belongs to precisely one of L and its conjugate. A nonrational projective line L and its conjugate intersect at one rational point, and L contains no other rational point (two rational points would determine a rational line). Their symmetric difference has 18 points, or nine moving conjugate pairs. There are (91−13)/2=39 moving point pairs, and likewise 39 distinct physical probe choices up to taking the conjugate (choosing both never helps for a clean cover). A rational probe detects nothing.

Over F4, the rational line underlying a moving pair names that pair uniquely. Over F9 there are three different moving conjugate pairs on each rational line, because it contains 10 points of which 4 are rational. Likewise, three conjugate line pairs share each rational center. Collapsing either side to its rational name would discard the very test data needed for the cover.

## Proof certificate

Write F9=F3[t]/(t²−2), and encode a+bt by a+3b, 0≤a,b<3. With normalized first nonzero coordinate 1, an explicit optimum uses the row-span annihilators
```
(1,3,0) (1,4,0) (1,5,0) (1,0,3)
(1,0,4) (1,1,5) (1,3,1) (1,5,1).
```
The executable lower bound exhausts all seven-probe covers. Choose an uncovered point pair with the fewest still-available probes. Any cover must choose at least one of those probes. Branch on its first such choice in a fixed order, excluding earlier choices in later branches. Each probe covers at most nine of the still-uncovered pairs, giving a safe additional pruning rule. The search for budgets five through eight visits 424,708 nodes in the given order; direct union verifies the positive witness. This is where the full marked incidence tensor improves on its projection to center names or a scalar coverage bound.

```js
const add=(x,y)=>(x%3+y%3)%3+3*((Math.floor(x/3)+Math.floor(y/3))%3);
const mul=(x,y)=>((x%3*(y%3)+2*Math.floor(x/3)*Math.floor(y/3))%3)+3*((x%3*Math.floor(y/3)+y%3*Math.floor(x/3))%3);
const F=x=>x%3+3*((3-Math.floor(x/3))%3);
const dot=(x,y)=>x.reduce((s,v,i)=>add(s,mul(v,y[i])),0);
const P=[];for(let i=0;i<3;i++)for(let j=0;j<9**(2-i);j++)P.push([...Array(i).fill(0),1,...Array.from({length:2-i},(_,k)=>Math.floor(j/9**k)%9)]);
const moving=P.filter(x=>x.some(y=>y>=3)&&x.join("")<x.map(F).join(""));
const A=moving.map(x=>moving.reduce((s,y,j)=>s|((!dot(x,y)!==!dot(x.map(F),y))?1n<<BigInt(j):0n),0n));
const hit=Array.from({length:39},(_,j)=>A.reduce((s,m,i)=>s|(m>>BigInt(j)&1n?1n<<BigInt(i):0n),0n));
const wt=n=>{let c=0;for(;n;n&=n-1n)c++;return c;};
const full=(1n<<39n)-1n;
let best=null,nodes=0;
function go(S,V,B,b){
 nodes++;if(!S){best=B;return true;}if(!b||wt(S)>9*b)return false;
 let C=0n,c=100,k=0;
 for(let t=S;t;t&=t-1n){const x=t&-t;while((x>>BigInt(k))!==1n)k++;const H=hit[k]&V,w=wt(H);if(w<c){c=w;C=H;if(!c)return false;}}
 for(;C;C&=C-1n){const x=C&-C,j=x.toString(2).length-1;V^=x;if(go(S&~A[j],V,B.concat(j),b-1))return true;}
 return false;
}
if(moving.length!==39||A.some(x=>wt(x)!==9))throw Error("field incidence");
const r5=go(full,full,[],5), r6=r5||go(full,full,[],6);
const r7=r6||go(full,full,[],7);const r8=r7||go(full,full,[],8);if(r7||!r8||best.reduce((s,j)=>s|A[j],0n)!==full)throw Error("optimum");
console.log({optimum:8,best:best.map(i=>moving[i]),nodes});
```
