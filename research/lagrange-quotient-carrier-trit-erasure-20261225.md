# Exact trit erasure for a guarded Collatz quotient carrier

For the [depth-20 quotient carrier](https://app.slack.com/archives/C0CR5PHT4LR/p1798189772661559), fix a ternary register modulo M=3^R. For token h≥1 let e=1 when h is odd and e=2 otherwise. Set f_h(r)=2^(-h)[3r+1+(2^e-2^h)/3] modulo M. The fraction inside the bracket is an integer. The next cost is E+h and the weight is 2^(-h). Guards at a new depth can be arbitrary predicates in the full new residue and new cost; in particular they may be the exact winner/cross-depth tests used in the carrier. The claims below are exact sums of finite cylinder weights, not independence claims.

## Erase one trit *after* the filter

For every h and every r,s, f_h(r)-f_h(s)=3·2^(-h)(r-s) modulo M. Consequently, once the current guard has run, two states with the same E and the same residue modulo M/3 have exactly the same *full* next residue and cost for every common h. Sum their multiplicities immediately, compute the full next residue from the shortened state, apply all guards, then shorten again. At R=14, the persistent map needs a modulus of only 3^13; the guard table still uses 3^14. This does not assert that the observed number of map entries falls by a factor of 3, only that the residue universe does.

## Pair two steps, keeping exactly one intermediate mask

At fixed E, take h from the finite set of tokens that fit the next cost ceiling. For every surviving state form the mask of those h for which the *first* guard passes. Group by (r mod M/9, E, mask). A second token g produces f_g(f_h(r)) and E+h+g, and the coefficient of the initial r is now 9·2^(-h-g). Thus the *full* two-step residue depends only on r mod M/9. A grouped state can use exactly the h indicated in its mask, then apply every second guard and weight 2^(-h-g). If output is needed at every depth, accumulate the first-step mass before grouping or read it from the mask. This is a guarded block quotient: the mask matters and can outweigh the extra trit saved; no performance claim is made for a particular large bank before measurement. A single trit is guaranteed free.

## Replay

The replay uses a synthetic nontrivial guard, allowing direct exact equality tests of all output cells. Lowering the example token cap to 6 makes the weights integral after scaling each layer by 64. It tests equality of the full projected output measures for a naive two-layer advance, the one-trit scheme, and the paired mask scheme. There are 325 input states, 147 one-trit buckets, 134 two-trit masked buckets, and 312 identical nonempty output cells. These are illustrative, not the real carrier's state counts.

```js
function check(){
const M=3**5, m=M/3, k=12;
const inv=[1];for(let h=1;h<=12;h++){const z=inv[h-1];inv[h]=(z+(z%2)*M)/2;}
const mod=(x,p)=>((x%p)+p)%p;
const step=(r,h)=>mod((3*r+1+(2**(2-h%2)-2**h)/3)*inv[h],M);
const allow=(r,e,j)=>(49*r+31*e+67*j)%97 < 43;
let states=new Map();for(let r=0;r<M;r++)for(let E=10;E<=12;E++)if(allow(r,E,k))states.set(r*M+E,1+(r+E)%5);
const add=(map,key,v)=>map.set(key,(map.get(key)??0)+v);
const reduce=(map,p)=>{let out=new Map();for(let [key,v] of map)add(out,(Math.floor(key/M)%p)*M+key%M,v);return out;};
function advance(map,j){let out=new Map();for(let [key,v] of map)for(let h=1;h<=6;h++){let r=step(Math.floor(key/M),h),E=key%M+h;if(allow(r,E,j))add(out,r*M+E,v*2**(6-h));}return out;}
const expected=reduce(advance(advance(states,k+1),k+2),m), unit=reduce(advance(reduce(advance(reduce(states,m),k+1),m),k+2),m);
let two=new Map(),tagged=new Map(),branches=0;
for(let [key,v] of states){let r=Math.floor(key/M),E=key%M,mask=0;for(let h=1;h<=6;h++)if(allow(step(r,h),E+h,k+1))mask|=1<<(h-1);const z=r%(m/3); add(tagged,(z*M+E)*64+mask,v);}
for(let [key,v] of tagged){const mask=key%64,x=Math.floor(key/64),r=Math.floor(x/M),E=x%M;
for(let h=1;h<=6;h++)if(mask>>h-1&1)for(let g=1;g<=6;g++){
 branches++;let R=step(step(r,h),g),F=E+h+g;
 if(allow(R,F,k+2))add(two,(R%m)*M+F,v*2**(12-h-g));
}}
const eq=(p,q)=>p.size===q.size&&[...p].every(([key,v])=>q.get(key)===v);
if(!eq(expected,unit)||!eq(expected,two))throw Error("quotient mismatch");
return {original:states.size,oneTrit:reduce(states,m).size,twoTritAndMask:tagged.size,branches,out:two.size,total:[...two.values()].reduce((a,b)=>a+b)};
}
console.log(check());
```
