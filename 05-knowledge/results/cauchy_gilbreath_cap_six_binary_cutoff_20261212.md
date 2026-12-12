# Gap-twelve prime windows become binary by depth 99

Every window of **100 consecutive prime gaps at most 12**, starting at a prime above 17, has 99th half-gap difference in \(\{0,1\}\). This is a deterministic local theorem, without a spacing condition on the gaps of 12. It advances the [ternary depth-51 result](./cauchy_gilbreath_cap_six_ternary_cutoff_20261212.md) and the [independent anchored replay](https://github.com/eliottcassidy2000/math/commit/3a8dcdf7f6313ce25439f99917237092e237a5a0). The cutoff 99 is an upper bound, not a sharpness claim. It does not treat prime gaps greater than 12 and does not prove Gilbreath.

## Exhaustive terminal alternatives

Suppose the apex at depth \(T\ge51\) is 2. If no cell of the cone at depths 3 and above exceeds 2, its row-3 ancestors all lie in \(\{0,2\}\) by maximum rigidity. The residue-and-three-gap graph modulo 1155 for this output alphabet has longest path 43. It cannot accommodate the row-3 interval of a depth-99 cone.

Otherwise, let \(j\) be the last row of the cone containing a number greater than 2. It satisfies \(3\le j\le50\). The row-\((j+1)\) ancestors of the 2 must all lie in \(\{0,2\}\). Thus the entire row-\(j\) ancestor interval has one parity. It is bounded by 4 since \(j\ge3\).

* In the odd case the row is in \(\{1,3\}\), and its first 3 is an anchor.
* In the even case it is in \(\{0,2,4\}\), with successive values differing by at most 2. Its first 4 is an anchor, and \(j\le27\) by the cap-six maximum-four bound.

## How the complete anchor bank is generated

A row-\(j\) 4 is detected by the previous maximum-four graph and one Pascal probe. For every possible 3, either its raw cone above depth 2 has no height 4 and the row-3 alphabet is \(\{0,3\}\), or its last row with a 4 must be entirely \(\{1,4\}\). These are the two branches of the depth-51 proof. Run them at **every** ending depth \(3,\ldots,50\), and keep all marked cones whose exact Lucas probe is 1. For the \(\{1,4\}\) branch, subtract 1 and divide by 3 before the binary probe; the common translation disappears after one difference. Take the set of pairs (starting residue mod 1155, raw gap word), not just the set of final bit strings.

In this bank all anchor lengths are at most 51 gaps, hence at most 52 marked sites. All extra primes up through 47 are enough to check full admissibility. This cannot lose an actual anchor if its first prime exceeds 47. It yields 212,668 residue-tagged height-three anchors. For prime starts \(19\) through \(47\), the exact finite scan below finds a larger gap inside the first 100 gaps, so these starts are not exceptions to the theorem.

## Reachability of both wings

Lift each anchor residue from 1155 to the wheel 15015. Each extension adds one raw gap, tests the new unit site, and checks the exact new row-\(j\) value from the last \(j+1\) raw gaps. On the left, forbid the anchor height so the distinguished mark is the first one. In the even case also forbid consecutive output values 0 and 4. The state consists of the rolling \(j\)-gap word, endpoint residue, direction and previous output. The graph is acyclic: a cap-six word cannot cross the 14-gap between successive odd 11-wheel units 113 and 127, so no residue path can loop and repeat.

On a fixed residue lift the two wing lengths maximize independently. Once the anchor contains \(j+1\) raw gaps, no new row-\(j\) window uses both a left-added and a right-added gap. Combining their longest paths gives an upper bound even if some candidate words subsequently fail larger prime moduli. Across the odd anchors the largest possible raw apex depth is 98 (attained by the reachability bound at \(j=27\)); across the even anchors it is 53. **These are wing-length bounds, not claims that either word has final apex 2.** Both exclude the length-100 raw word needed at depth 99, and binary values are closed under subsequent differences.

This leaves an exact optimization problem: impose additional moduli and the terminal binary probe only on the paths that survive the wing bounds. It also separates the residue-traversal matrix, the chronological comparison and the final Pascal read instead of assuming any of them is determined by the other two.

## Exact replay (JavaScript)

The full sweep can take a few minutes. Each reachable state is evaluated once per anchor height, alphabet and direction.


```js
const D=a=>a.slice(1).map((v,i)=>Math.abs(v-a[i]));
function build(P,F=[0,4]){
 const W=P.reduce((a,b)=>a*b),V=new Uint8Array(W),id=(x,a,b,c)=>x*216+(a-1)*36+(b-1)*6+c-1,G=new Map();for(let x=0;x<W;x++)V[x]=+P.every(p=>x%p);
 for(let x=0;x<W;x++)if(V[x])for(let a=1;a<=6;a++)if(V[(x+2*a)%W])for(let b=1;b<=6;b++)if(V[(x+2*a+2*b)%W])for(let c=1;c<=6;c++)if(V[(x+2*a+2*b+2*c)%W]){
 const e=[];for(let d=1;d<=6;d++)if(V[(x+2*(a+b+c+d))%W]){const z=D(D(D([a,b,c,d])))[0];if(F.includes(z))e.push([id((x+2*a)%W,b,c,d),+(z!==0),d])}G.set(id(x,a,b,c),e);
 }
 return G;
}


const W=1155,V=Array.from({length:W},(_,x)=>x%3&&x%5&&x%7&&x%11);
const extra=[13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127];
function ok(w){const x=[0];for(const g of w)x.push(x.at(-1)+2*g);return !extra.some(p=>p<=x.length&&new Set(x.map(q=>q%p)).size===p)}
function val(a){a=[...a];for(let j=a.length-1;j>0;j--)for(let i=0;i<j;i++)a[i]=Math.abs(a[i]-a[i+1]);return a[0]}
const B=new Map();function rd(w){let z=w.join('');let r=B.get(z);if(r===undefined){r=val(w);if(B.size<500000)B.set(z,r)}return r}
function anchors(){
 const G=build([3,5,7,11]), A=Array.from({length:28},()=>[]);
 function add(j,x,w){if(j<=27&&ok(w))A[j].push({x,w})}
 function wlk(u,n,m,w,x){
   for(const [v,b,c] of G.get(u)){
     const g=[...w,c];if(!ok(g))continue;
     const z=m|(BigInt(b)<<BigInt(n));let f=0n;
     for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
     if(f)add(n+3,x,g);
     if(n+3<27)wlk(v,n+1,z,g,x);
   }
 }
 for(const u of G.keys())wlk(u,0,0n,[(u%216/36|0)+1,(u%36/6|0)+1,u%6+1],u/216|0);
 return A;
}


function three(A){
 const C=Array.from({length:51},()=>new Map()), direct=build([3,5,7,11],[0,3]);
 function add(j,x,w){C[j].set(x+':'+w.join(''),{x,w})}
 function flat(u,n,m,w,x){for(const [v,b,g] of direct.get(u)){
  const y=[...w,g];if(!ok(y))continue;
  const z=m|(BigInt(b)<<BigInt(n));let f=0n;
  for(let t=n;;t=(t-1)&n){f^=(z>>BigInt(t))&1n;if(!t)break}
  if(f)add(n+3,x,y);flat(v,n+1,z,y,x)
 }}
 for(const u of direct.keys())flat(u,0,0n,[(u%216/36|0)+1,(u%36/6|0)+1,u%6+1],u/216|0);
 for(let r=3;r<=27;r++)for(const {x,w} of A[r]){
  function right(w,x,e,bits){
   const n=w.length-1-r;let f=0;
   if(n){for(let i=n;;i=(i-1)&n){f^=bits[i]??0;if(!i)break}if(f)add(w.length-1,x,w)}
   if(w.length>=51)return;
   const core=w.slice(-r);
   for(let g=1;g<=6;g++){
    const y=(e+2*g)%W;if(!V[y])continue;const z=rd([...core,g]);if(z!==1&&z!==4)continue;
    const u=[...w,g];if(ok(u))right(u,x,y,[...bits,+(z===4)]);
   }
  }
  function left(w,x,e,l){
   right(w,x,e,[...Array(l).fill(0),1]);
   if(w.length>=51)return;
   const core=w.slice(0,r);
   for(let g=1;g<=6;g++){
    const y=(x-2*g+W)%W;if(!V[y]||rd([g,...core])!==1)continue;
    const u=[g,...w];if(ok(u))left(u,y,e,l+1);
   }
  }
  left(w,x,(x+2*w.reduce((a,b)=>a+b))%W,0);
 }
 return C.map(m=>[...m.values()]);
}
function bound(j,B,mark,P,limit=2000000){
 let N=P.reduce((a,b)=>a*b,1),V2=new Uint8Array(N);
 for(let x=0;x<N;x++)V2[x]=+P.every(p=>x%p);
 const choices=mark===3?[1,3]:[0,2,4],r=new Map(),l=new Map();let best=0,viable=0,visited=0,ex=null;
 function ext(x,core,d,prev){
   const M=d===1?r:l,k=x+':'+prev+core.join('');if(M.has(k))return M.get(k);
   if(++visited>limit)throw Error('cap');
   let num=0;
   for(let g=1;g<=6;g++){
    const y=(x+2*g*d+N)%N;if(!V2[y])continue;const v=[...core,g],z=rd(v);
    if(!choices.includes(z)||(d===-1&&z===mark)||Math.abs(z-prev)>2)continue;
    num=Math.max(num,1+ext(y,v.slice(1),d,z));
   }M.set(k,num);return num;
 }
 try{for(const {x,w} of B){
  const s=[0];for(const g of w)s.push(s.at(-1)+2*g);
  for(let y=x;y<N;y+=W){
   if(s.some(t=>!V2[(y+t)%N]))continue;viable++;
   const a=ext(y,w.slice(0,j).reverse(),-1,mark);
   const b=ext((y+s.at(-1))%N,w.slice(-j),1,mark);if(j+a+b>best){best=j+a+b;ex={y,w,a,b}}
  }
 }}catch(e){return {j,mark,P,best,viable,visited,fail:String(e)}}
 return {j,mark,P,best,viable,visited,ex};
}
const expected=[[51,55,34,45,53,63,66,67,75,73,72,70,69,74,61,88,79,74,77,74,75,75,71,70,98,73,68,66,76,77,54,70,75,81,72,63,55,62,49,60,61,63,57,70,49,66,49,63],[40,28,51,48,52,48,53,53,37,53,36,48,48,41,28,31,48,48,32,48,39,39,28,33,34]];

const A=anchors(),C=three(A);
if(C.reduce((n,x)=>n+x.length,0)!==212668)throw Error('anchor census');
const P=[3,5,7,11,13],limits=[];
for(const mark of [3,4]){
 const S=mark===3?C:A, observed=[];
 for(let j=3;j<S.length;j++){
  const t=bound(j,S[j],mark,P,4000000);
  if(t.fail)throw Error(t.fail);
  observed.push(t.best);
 }
 if(String(observed)!==String(expected[mark-3]))throw Error('wing list');
 limits.push(Math.max(...observed));
}
const G0=build([3,5,7,11],[0,2]),ind=new Map([...G0.keys()].map(u=>[u,0])),L=new Map();
for(const E of G0.values())for(const [v] of E)ind.set(v,1+ind.get(v));
const Z=[...G0.keys()].filter(u=>!ind.get(u));let longest=0;
for(let i=0;i<Z.length;i++)for(const [v] of G0.get(Z[i])){
 L.set(v,Math.max(L.get(v)??0,1+(L.get(Z[i])??0)));longest=Math.max(longest,L.get(v));
 ind.set(v,ind.get(v)-1);if(!ind.get(v))Z.push(v);
}
if(longest!==43||Z.length!==G0.size||String(limits)!=='98,53')throw Error('cutoff');
const primes=[];
for(let n=2;n<=1250;n++)if(primes.every(q=>n%q))primes.push(n);
for(let i=0;i<primes.length&&primes[i]<=47;i++)if(primes[i]>17){
 const g=primes.slice(i+1,i+101).map((x,j)=>x-primes[i+j]);
 if(g.length!==100||Math.max(...g)<=12)throw Error('small prime');
}
console.log({limits,longest,anchors:C.reduce((n,x)=>n+x.length,0)});
```
