# Two square-marked Collatz joins cannot share a seed through length 30

[Shannon's raw-square horizons](https://github.com/eliottcassidy2000/math/blob/1aaf629926b15b7d2c948dae3a62624c511e3a68/research/collatz-first-two-landings-fresh-rival-raw-square-exact-horizons.md) give real square-sum rivals at the first and second landings, separately. The witnesses cannot be glued by assuming the same seed. In fact there is **no simultaneous pair of fresh smaller rivals through length 28 at both landings**, in either unit lane, for any k≥7 and admissible m. The obstruction uses only six or nine ternary digits of the same B=8^k m, after the individually necessary square tests.

Use n=B−5, m≡1 mod 8, B a ternary unit, and actual landings y_j=3^jB/2^j−d_j, d_1=7,d_2=10. At each landing require a separate positive rival z<n, a fresh incoming edge (first inverse even), and y_j+z an integer square. We impose no relation between the rival labels themselves. Apply the cited exact finite tape compiler and its square-progression guard, but keep the legal ternary cylinder B≡b mod 3^h of every surviving tape. All square and height gates act on the **raw** labels. This is a necessary filter for a shared seed; no claim is made that pairwise-compatible cylinders would themselves give simultaneous squares.

At depth d truncate each cylinder to precision min(h,d). Two retained cylinders have a common extension iff they agree through the smaller of their lengths. Compare all first-landing cylinders to the second-landing tapes only after their own square gates. The number of second tapes whose truncated cylinders meet at least one first tape is:
`
depth           1    2    3    4    5    6    7    8    9
B = 1 mod 3     9    9    9    9    8    0
B = 2 mod 3   474  474  474  464  399  274   20    1    0
`
So the smallest separating depth *in this cylinder filter and horizon* is 6 or 9. The first landing has 113 square-eligible tapes in lane 1 and 4,702 in lane 2. The numbers in the table count second tapes, not distinct cylinders. The depth-8 survivor in lane 2 is eliminated by the next digit without selecting a new dyadic address.

**Extension to length 30, including the nonunit lane.** A longer scan with an indexed prefix join rules out both fresh square chords at lengths at most 30 on a shared seed, for all three lanes B mod 3. There are (42,634,180), (375,17), (11,497,1,064) eligible tape counts at the respective landings in lanes 0,1,2. No pair survives the full ternary cylinders. The unit-lane length-28 incompatibility was also obtained independently in [Euler's concurrent note](https://github.com/eliottcassidy2000/math/blob/0dff6d39e5fbdcdd960ff18b121ce18f1d24de03/research/collatz-early-square-chords-incompatible-through-28.md). The sharper separating depths above refer to horizon 28.

The negative result is specifically about both fresh square chords, not ordinary joins, first descent, or unbounded tape lengths. It demonstrates the need to keep the common seed in an integral comparison: each projection has infinitely many witnesses, yet the fibers over the shared seed are disjoint in this finite horizon.

## Replay

The scan and one-tape arithmetic guards are credited to the source above; the prefix intersection and exact depth assertions are new. The trie stores both the descendants' ancestor keys and the literal roots. A retained root from the second landing overlaps either a deeper first root with the same prefix or a shorter first root of which it is a descendant.

```js
function scan(z,p,q,L){const B0=2n**21n, good=[];const P=Array.from({length:L+3},(_,i)=>3n**BigInt(i));const pow=Array.from({length:L+3},(_,i)=>2n**BigInt(i));const inv=(a,m)=>{let [x,y,c,d]=[a,m,1n,0n];while(y){let q=x/y;[x,y,c,d]=[y,x%y,d,c-q*d]}return (c%m+m)%m};let max=l=>L-l;
function dfs(a,b,d,h,w){
 let l=w.length,g=P[Math.min(h,z===7?1:2)];if(b%g)return;
 if(a<d){if(a*B0+b>=(B0-5n)*d)throw Error('contractor not yet below at lower endpoint');let r=P[Math.max(0,h-(z===7?1:2))],R=r===1n?0n:((-b/g*inv((a/g)%r,r))%r+r)%r;good.push({l,w,R,r,h,a,b,d,z});}
 else{if(a*B0+b<(B0-5n)*d)throw Error("exceptional slope "+w);if(max(l)>0){let D=pow[max(l)], Q=P[max(l)], pa=a*D,pb=D*(b-d)+d*Q,pd=d*Q;if(pa>=pd&&pa*B0+pb>=(B0-5n)*pd)return;}}
 if(l===L)return;
 dfs(2n*a,2n*b,d,h,w+"0");dfs(2n*a,2n*b-d,3n*d,h+1,w+"1");
}
dfs(2n*p,-2n*BigInt(z)*q,q,0,"0");return good;}

const mod=(x,p)=>(x%p+p)%p;
function pw(x,n,p){let r=1n;for(;n;n>>=1n,x=x*x%p)if(n%2n)r=r*x%p;return r}
const cache=new Map;
function factors(n){
 if(cache.has(n))return cache.get(n);
 let m=n,out=[];
 for(let p=3n;p*p<=m;p+=2n)if(m%p===0n){let e=0;while(m%p===0n){m/=p;e++}out.push([p,e]);}
 if(m>1n)out.push([m,1]);cache.set(n,out);return out;
}
function guard(w,j){
 const q=2n**BigInt(j),D=w.d/q,C=(w.b-BigInt(w.z)*w.d)/q;
 if(!C)throw Error("zero shadow needs its own precision");
 let c=C,v=0;while(c%2n===0n){c/=2n;v++}if(v>=17)throw Error("precision");
 if(v%2||mod(c*D,8n)!==1n)return 2n;
 for(const [p,e] of factors(2n**BigInt(w.l)+3n**BigInt(w.h))){
  let v=0,c=C;while(v<e&&c%p===0n){v++;c/=p;}
  if(v!==e&&(v%2||pw(mod(c*D,p),(p-1n)/2n,p)!==1n))return p;
 }
 return 0n;
}
const X=scan(7,3n,2n,28).filter(w=>w.r>1n&&!guard(w,1)),Y=scan(10,9n,4n,28).filter(w=>w.r>1n&&!guard(w,2));
function test(X,Y){
 const out=[];for(let t=1,r=3n;t<19;t++,r*=3n){const d=X.map(a=>[a.r<r?a.r:r,a.R]);const e=Y.map(a=>[a.r<r?a.r:r,a.R]);
 let D=new Set(d.map(([r,b])=>r+":"+(b%r))), E=new Set(e.map(([r,b])=>r+":"+(b%r)));
 const map=new Map;for(const [r,b] of d){for(let p=r;p>=1n;p/=3n)map.set(p+":"+(b%p),true);}
 let n=0;for(const [r,b] of e){let keep=map.has(r+":"+(b%r));for(let p=r/3n;p>=1n&&!keep;p/=3n)keep=D.has(p+":"+(b%p));if(keep)n++;}
 out.push([t,D.size,E.size,n]);if(!n)break;}return out;
}
const want=[[9,9,9,9,8,0],[474,474,474,464,399,274,20,1,0]];
for(let lane of [1n,2n]){
 const a=test(X.filter(w=>w.R%3n===lane),Y.filter(w=>w.R%3n===lane));
 if(String(a.map(row=>row[3]))!==String(want[Number(lane)-1]))throw Error(JSON.stringify(a));
}

```

### Optional longer replay

Keep the source definitions of scan and guard from above, and replace the length-28 invocation and checks by this block. It indexes the cheapest literal root and the cheapest descendant at every retained ancestor, rather than taking a product of the tape lists.

```js
const X=scan(7,3n,2n,30).filter(w=>w.r>1n&&!guard(w,1)),Y=scan(10,9n,4n,30).filter(w=>w.r>1n&&!guard(w,2)); 
function pick(X,Y){
 const pows=[1n];while(pows.at(-1)<=3n**30n)pows.push(pows.at(-1)*3n);
 let depth=Object.fromEntries(pows.map((x,i)=>[String(x),i])); const G=new Map, R=new Map;
 function put(map,key,v){const old=map.get(key);if(!old||v.l<old.l)map.set(key,v);}
 for(const a of X){
  const v=depth[String(a.r)];
  put(G,v+":"+a.R,a);for(let k=0;k<=v;k++)put(R,k+":"+(a.R%pows[k]),a);
 }
 let best=null,hist={};for(const b of Y){const v=depth[String(b.r)];let a=R.get(v+":"+b.R);
  for(let k=0;k<v;k++){let p=G.get(k+":"+(b.R%pows[k]));if(p&&(!a||p.l<a.l))a=p;}
  if(a){let row=hist[b.l]??=Infinity;hist[b.l]=Math.min(row,a.l); let cand=[a.l+b.l,Math.max(a.l,b.l),a,b];if(!best||cand[0]<best[0])best=cand;}}
 return {n:[X.length,Y.length],hist,best:best&&best.slice(2).map(a=>[a.l,a.w,String(a.R),String(a.r)])};
}
const want=[[42634,180],[375,17],[11497,1064]];
for(let i of [0n,1n,2n]){const a=pick(X.filter(w=>w.R%3n===i),Y.filter(w=>w.R%3n===i));if(a.best!==null||String(a.n)!==String(want[Number(i)]))throw Error(JSON.stringify(a));}
```
