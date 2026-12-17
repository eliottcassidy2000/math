# A Pascal description of the first possible return to the cap-five edge

The [two-unit-deficit horizon](https://github.com/eliottcassidy2000/math/blob/a1861da0cc75848422f9d25f94c4ae2befcc6a1f/research/littlewood-gilbreath-mod3-edge-drive-first-two-deficit-horizons.md) stops before a zero can reopen the plateau. At deficit **three** the return is possible, but the entire return family is still finitely checkable. The exact last lengths with total deficit at most three are **33, 25, 21, 21** on 7#, 11#, 13#, and 17#, respectively. If the edge is required actually to return to 3 after its zero, the last lengths are **31, 18, 18, 18**. These are bounds for wheel-admissible cap-five half-gap words, not the original prime wall.

## Why the return is a Pascal row

For r≥2 let D_r=3r+3−sum(b_t) over 0≤t<r, with b_t the exposed edge. After fold 1 all local entries from fold 2 onward are in {0,1,2,3}. A move from below 3 to 3 must come from zero. If D_r≤3 and there is such a move, the zero spends the whole budget: b₀=5, b₁=4, and every b_t at t≥2 is 3 except for exactly one zero.

Let c_i be the incoming second-fold row. If all its exposed-edge values are multiples of 3, so are all its inputs c_i. To see this, induct on the length: when the first i inputs are multiples of 3, their initial triangle is too, and the new diagonal driven by c_i carries its residue up to sign. Its terminal value can be 0 mod3 only if c_i is 0 mod3. Since the cap is 3, divide by 3 and obtain a genuine binary XOR difference rule. Its finite Pascal map from input to edge is its own inverse over F₂, by the binomial convolution identity.

If j is the index of the sole zero in the edge of that binary row, the required input bit at i is
`[i=0] XOR (binom(i,j) mod 2)`.
The first term is the inverse of the all-ones edge. Lucas's binary rule makes the second `[(i & j)=j]`, hence periodic after the initial index. Up to the first zero the original word is at equality, so j≤H−2, where H is the known zero-deficit horizon. To test the whole family, track (current unit residue, last original gap, last first-fold difference) and the periodic bit index. Consecutive first-fold differences must have absolute difference 0 or 3 as instructed by that bit. Stop at an empty frontier or detect a repeated frontier in one period phase; no arbitrary lookahead bound is needed. A return exists exactly when the resulting horizon is at least j+4.

For no return, all length-r words with r≥6 and deficit at most three have an initial plateau from fold 2, possibly followed by at most three lower edge values. (Without any plateau they spend at least r−2.) Use the earlier constant-first-fold-tail graph and explicitly check these short suffixes, with the added rule that no suffix edge is allowed to equal 3 again. The largest no-return lengths are 33,25,21,21; in this menu real returns do not extend those horizons, even though they occur.

## Replay

The parameters P=105,1155,15015,255255 are the odd parts of the wheels. Traversal uses unit endpoints, not consecutive-survivor requirements.

```js

function run(P,H){
 const is=new Uint8Array(P);for(let x=0;x<P;x++)is[x]=[3,5,7,11,13,17].every(p=>P%p||x%p);
 const init=[];for(let x=0;x<P;x++)if(is[x]&&is[(x+5)%P]&&is[(x+6)%P])init.push((((x+6)%P)*6+1)*5+4);
 function hole(j){
  let L=2, cur=new Set(init), seen=new Set();
  const period=2**Math.ceil(Math.log2(j+1));
  for(;;){
   const i=L-2, bit=+(i===0)^+((i&j)===j), delta=3*bit;
   const key=+(i===0)+':'+(i%period)+':'+[...cur].sort((a,b)=>a-b).join();
   if(seen.has(key))return Infinity;seen.add(key);
   let nxt=new Set();
   for(let k of cur){let d=k%5,q=(k-d)/5,g=q%6,x=(q-g)/6;
    for(let y=1;y<=5;y++){let z=(x+y)%P,f=Math.abs(y-g);if(is[z]&&Math.abs(d-f)===delta)nxt.add((z*6+y)*5+f);}}
   if(!nxt.size)return L;
   ++L;cur=nxt;
  }
 }
 const edge=w=>{let x=0;while(w.length){x=w[0];w=w.slice(1).map((v,i)=>Math.abs(v-w[i]));}return x;};
 let layer=new Map(),best=0,seen=new Set(),L=3;
 const add=(M,x,g,d,p,w)=>{let k=(((x*6+g)*5+d)*4+p);if(!M.has(k))M.set(k,{x,g,d,p,w});};
 for(let x=0;x<P;x++)if(is[x])for(let a=1;a<=5;a++)if(is[(x+a)%P])for(let b=1;b<=5;b++)if(is[(x+a+b)%P])for(let c=1;c<=5;c++){
   let y=(x+a+b+c)%P;if(!is[y])continue;let h=Math.abs(a-b),d=Math.abs(b-c),p=9-a-h;
   if(p<=3&&Math.abs(h-d)===3)add(layer,y,c,d,p,[a,b,c]);
 }
 while(layer.size){
  const state=[...layer.keys()].sort((a,b)=>a-b).join();if(seen.has(state))throw Error("cyclic plateau");seen.add(state);
  let next=new Map();for(let z of layer.values()){
   best=Math.max(best,L);
   for(let a=1;a<=5;a++){let y=(z.x+a)%P,w=z.w.concat(a);if(!is[y])continue;
    if(Math.abs(a-z.g)===z.d){add(next,y,a,z.d,z.p,w);continue;}
    function tail(x,w,p){const c=3-edge(w);if(c===0||p+c>3)return;best=Math.max(best,w.length);
     for(let t=1;t<=5;t++)if(is[(x+t)%P]&&p+c<3)tail((x+t)%P,w.concat(t),p+c);
    }
    tail(y,w,z.p);
   }
  }++L;layer=next;
 }
 const holes=Array.from({length:H-1},(_,j)=>hole(j));
 return {P,best,holes,max:Math.max(best,...holes)};
}

const r=[[105,32],[1155,22],[15015,21],[255255,21]].map(([P,H])=>run(P,H));
const out=r.map(o=>[o.max,Math.max(...o.holes.filter((v,j)=>v>=j+4))]);
if(JSON.stringify(out)!=="[[33,31],[25,18],[21,18],[21,18]]")throw Error(JSON.stringify(out));
console.log(out);
```

The Pascal connection is exact only because the returning deficit-three pattern forces multiples of 3 throughout the second-fold row. Additional nonzero deficits need not stay in that binary carrier. No linear approximation of general absolute differences is being used.
