# A third of the horn recursion is forced to lose every fixed 24-state board

**Exact bound.** Begin the binary commutator recursion for the Alexander exterior with an order-seven element of (G=GL(3,2)). Keep every node from the root through depth (d). The smallest possible number of nodes whose element has no fixed state in (G/C_7) is
    (2^(d+1) - 1 - [d even]) / 3.
In particular the sharp limiting fraction is **one-third**. It is attained at all depths simultaneously by one infinite horn monodromy. All its nodes nevertheless have at least one fixed state in the coarser eight-point action. This combines [the local commutator obstruction at seven](https://github.com/eliottcassidy2000/math/commit/1efbed7d6536419195b1b5e53340448f9a090d56) with [the 24-state Chan–Pak refinement](https://github.com/eliottcassidy2000/math/commit/43ccc98f37eb35258b55a314fdeb9e8f2baeae9a).

## What the extra mark costs

The root is nonidentity; every descendant stays nonidentity because ([1,h]=[h,1]=1). A nonidentity element fixes a coset in (G/C_7) precisely when it has order seven. These elements fix three cosets: their Sylow seven group has normalizer of order 21. In the eight-point action (G/N_G(C_7)) they fix one. Order-three elements fix two coarse states (view (G) as (PSL_2(F_7)): an order-three element has two distinct eigenlines over (F_7)), but no refined state. Thus the forbidden refined states are not forbidden coarse states.

The following group facts are enough. For every order-seven parent, a pair of order-seven children is impossible, but a pair of orders 3 and 7 is possible. For every order-three parent, two order-seven children are possible. These assertions hold for both order-seven conjugacy classes separately; the replay tests every element, not one representative of each order.

## Sharp optimization, not just a possible rule

Let (A_d) be the minimum cost of a depth-(d) subtree rooted at *any given* order-seven element and (B_d) the corresponding minimum at a given order-three element. For any non-seven parent the cost is at least (B_d); that last assertion is part of the induction. At depth zero the two costs are 0 and 1. If (A_{d-1}≤ B_{d-1}), every child costs at least (A_{d-1}). An order-seven parent requires at least one costly child and can choose exactly one of order three, giving (A_d=A_{d-1}+B_{d-1}). An order-three parent can choose two cheap children, attaining the lower bound (B_d=1+2A_{d-1}) valid for all non-seven parents. Their difference alternates 1,0,1,0, proving the hypothesis at the next stage.

Consequently the substitutions (7↦(7,3)), (3↦(7,7)) attain every truncated optimum together. The numbers of order-three nodes in their successive layers are (0,1,1,3,5,11,…), with layer (j) equal to ((2^j-(-1)^j)/3). Summing gives the displayed result. This is a cumulative optimum, not a lower bound on the non-seven fraction of each separately optimized level.

Choose such children recursively as actual group elements. The assignments satisfy the horn commutator presentation and give a homomorphism from its exterior group. Its image is nontrivial perfect and contains an order-seven element, hence equals (G): a proper perfect image with 7 dividing its order would have order 28, 56 or 84, since a nontrivial perfect group has order divisible by four. The first two orders are solvable by Burnside; at order 84 the Sylow seven group is normal and the quotient of order 12 is solvable. Equivalently this is an actual eight-state exterior transport, not only a finite tree pattern. On the (A_5) side, the [all-unipotent golden recursion](https://github.com/eliottcassidy2000/math/commit/1efbed7d6536419195b1b5e53340448f9a090d56) can keep every branch of order five, so each branch continues to fix boards in either twelve-state orientation orbit (A_5/C_5).

### Exact finite group replay

```js
function mul2(a,b){
 let c=0;while(b){if(b&1)c^=a;b>>=1;a<<=1;if(a&8)a^=11;}return c;
}
const pow=[1];for(let i=1;i<7;i++)pow.push(mul2(pow[i-1],2));
if(new Set(pow).size!==7||mul2(pow[6],2)!==1)throw Error('field');
const G=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++){
 const L=pow.map(x=>((x&1)?a:0)^((x&2)?b:0)^((x&4)?c:0));
 if(new Set(L).size===7&&L.every(x=>x))G.push(L.map(x=>pow.indexOf(x)));
}
const mul=(p,q)=>q.map(i=>p[i]), inv=p=>p.map((_,j)=>p.indexOf(j));
const key=p=>p.join(''), D=new Set();
for(const p of G)for(const q of G)D.add(key(mul(mul(mul(p,q),inv(p)),inv(q))));

const ord=p=>{let r=p,k=1;const k0=p.map((_,i)=>i).join('');while(key(r)!==k0){r=mul(r,p);k++;}return k;};
const o=new Map(G.map(p=>[key(p),ord(p)]));
const rel=new Map();
for(const p of G)for(const q of G){const h=mul(mul(mul(p,q),inv(p)),inv(q));const z=key(h);
if(!rel.has(z))rel.set(z,new Set);
rel.get(z).add([o.get(key(p)),o.get(key(q))].sort((a,b)=>a-b).join());}
for(const [k,order] of o) {
 const choices=rel.get(k);
 if(order===7 && (choices.has("7,7") || !choices.has("3,7")))throw Error("order seven");
 if(order===3 && !choices.has("7,7"))throw Error("order three");
}
let a=0,b=1;
for(let d=0;d<24;d++){
 if(a!==(2**(d+1)-1-(d%2===0?1:0))/3)throw Error("depth");
 [a,b]=[a+b,1+2*a];
}
```
