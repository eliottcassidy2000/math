# Unit-cost clock comparison is NP-complete with exactly three coefficient primes

This closes the unit-cost, exactly-three-prime case left by the [weighted matching reduction](https://github.com/eliottcassidy2000/math/blob/8c3b7faca81ae55f187351200b55b8b2981565f4/research/witt-clock-bundled-comparison-three-primary-hardness.md). The allowed-pair graph is specified. A selected bank must connect the induced support of each coefficient prime, as in the [overlap graph criterion](https://github.com/eliottcassidy2000/math/commit/7e5914e30fff32254ebfc922fe936882c69b83fb). All comparisons cost one, and all orders are squarefree divisors of 30. Only support connectivity is optimized; verification of a given bank is in P.

## A link forced without adding primes

Reduce perfect [three-dimensional matching](https://www2.seas.gwu.edu/~simhaweb/champalg/tsp/papers/KarpOriginal.pdf) with q elements in each of three parts and m available triples. Call the three colors the primes 2,3,5. For each color i, use k for its cyclic successor and j for the remaining color. Give the root o and each triple chart x all three colors. An element e in part i gets a hub h with colors i,k, plus its own relay z of color k alone; join o–z–h.

For each incidence of x and its element hub h in part i, give the new private chart a colors i,j and the new private chart b all three colors. Add the path x–a–b–h. Apart from those paths and relays, allow only the selectable edge o–x for each triple. There are no repeated pairs.

All scaffold edges are forced:
- In the induced j-support, this incidence path ends at b, since h omits j. Its two edges x–a and a–b are bridges of a private dangling path.
- In the k-support, a is absent. Thus b has only its neighbor h, forcing b–h. All incidence paths at that hub have the same dangling suffix in k. Its only route to the rest of k is h–z–o, forcing both relay edges too.

These arguments hold in the entire allowed graph, so removing any named scaffold edge already disconnects at least one needed support. No prices or extra primes enforce the scaffold.

## After forcing, the three supports see the original matching instance

In color i, a hub from part i joins exactly its incident triple charts via complete subdivided paths. Its relay is absent. Incidence paths belonging to a different part contribute only dangling prefixes attached to triple charts, or dangling suffixes attached to the root by the new relays. Neither puts two original i-components together. Therefore, with every scaffold edge included but no selectable edges, the i-support has a root component and one component for each part-i element. As in the weighted proof, buying o–x reaches one element in each of the three parts.

There are 9m+6q forced comparisons: three length-three incidence paths per triple, and one length-two relay per element. Set the budget to 9m+7q. The remaining q unit comparisons meet all three connectivity tests iff their chosen triples cover every element, hence are a perfect three-dimensional matching. Missing-incidence inputs are already no instances and can be mapped to a fixed no instance. The graph grows linearly in m+q, membership in NP is immediate, and the orders used are only 2,3,5,6,10,15,30.

The replay below checks every nondegenerate instance with two elements per part, all its 6,160 selectable subsets, and every forced scaffold edge. This result requires a specified allowed-pair graph; it does not prove hardness when every chart pair is allowed, or make any claim about the Lean caller.

```js
function replay(){
function construct(q,T){
 const V=[],E=[];const v=mask=>{V.push(mask);return V.length-1;};const add=(x,y)=>E.push([x,y]);
 const root=v(7),H=Array.from({length:3},(_,i)=>Array.from({length:q},()=>{const k=(i+1)%3,z=v(1<<k),h=v((1<<i)|(1<<k));add(root,z);add(z,h);return h;}));
 const X=T.map(t=>{const x=v(7);for(let i=0;i<3;i++){const j=(i+2)%3,a=v((1<<i)|(1<<j)),b=v(7);add(x,a);add(a,b);add(b,H[i][t[i]]);}return x;});
 const req=E.length;
 X.forEach(x=>add(root,x));
 return {V,E,req};
}
function connected(V,E){
 for(let c=1;c<=4;c*=2){
 const p=V.map((_,i)=>i);function f(i){return p[i]===i?i:(p[i]=f(p[i]));}
 for(const [a,b] of E)if((V[a]&c)&&(V[b]&c))p[f(a)]=f(b);
 if(V.some((m,i)=>(m&c)&&f(i)!==f(0)))return false;
 }
 return true;
}
let checks=0;
for(let mask=0;mask<256;mask++){
 const q=2,T=[];for(let t=0;t<8;t++)if(mask>>t&1)T.push([t&1,(t>>1)&1,(t>>2)&1]);
 if([0,1,2].some(i=>[0,1].some(x=>!T.some(t=>t[i]===x))))continue;
 const {V,E,req}=construct(q,T);
 if(!connected(V,E))throw Error("all");
 for(let e=0;e<req;e++)if(connected(V,E.filter((_,i)=>i!==e)))throw Error("not forced");
 for(let f=0;f<1<<T.length;f++){
   const bank=E.filter((_,i)=>i<req||(f>>(i-req)&1));
   const cover=[0,1,2].every(i=>[0,1].every(x=>T.some((t,j)=>(f>>j&1)&&t[i]===x)));
   if(connected(V,bank)!==cover)throw Error("cover");
   checks++;
 }
}
return checks;
}
console.log(replay());
```
