# Two intersecting Hamming lines have minimum fills that are not nonagon tilings

Take the 81-word boundary on the union of two intersecting projective lines. In seven ternary coordinates write it as
```
(u+a, v, u+v, 2u+v, b, a+b, 2a+b),   u,v,a,b in F_3.
```
The first letter is shared. The two groups of three private letters form the two arms. Its exact minimum is 135 triangles by the distance-three lower bound, but **not every minimum assigns each codeword wholly to one nonagon fiber**. The exact number of minima is
```
2 * 108^9   +   18 * 3^12 * 108^3   +   6 * 3^18.
```
The three summands split zero, 18, and 27 codewords respectively. A split codeword uses the shared direction, but its two auxiliary flags are repaired in different projective lines. This contrasts with the [independent-line tiling dictionary](https://github.com/eliottcassidy2000/math/commit/6ecf88bb1d8ea55c5cec32331444fc58c5c73fd2).

## Every repair is in a named fiber, but one codeword can split

A parity-check matrix has columns (0,0,1) at the shared letter and (1,0,t), (0,1,t), t in F_3, at the private letters. These are distinct projective points, so the code has distance at least three. The exactly 81 boundary triangles in a minimum leave 162 distinct auxiliaries, and the 54 remaining triangles partition them. Their nearest boundary words and error directions are unique. An auxiliary-only triangle has three nonzero syndromes on an affine line, whose three projective directions, together with the triangle axis, form a projective line of four points. The only projective lines fully present in this union are the two given lines. Each repair is therefore in a named nonagon fiber. The two auxiliaries of a private boundary change must both lie in that arm; only a shared boundary change can split.

Fix a fiber of one arm. In it write (u,v,u+v,2u+v), with u shared relative to the constant other arm. There are three possible states for each local boundary point: no auxiliaries, both from an incident boundary line, or just one shared auxiliary. Let S be the split points and F the full points in this fiber. A full auxiliary pair has vector XOR equal to its corresponding boundary flag. The two possible shared halves at a split point differ by that same flag. Therefore the split subset must sum to zero in the quotient by the span of the nine boundary flags. In that quotient the nine half-classes have rank six; their dependence sets are exactly unions of the three complete u-levels. This is checked below on the literal 16-bit tensor table (all 512 subsets).

Every repair triangle has at most one shared error direction, so |S| <= (|S|+2|F|)/3, or |F|>=|S|. Hence a split fiber has exactly one full u-level of three split points. A nonsplit fiber is wholly filled or empty, by the ordinary nine-flag circuit relation. If a split fiber has exactly three full points, the local exact-cover replay gives:
```
all three full points lie in one other u-level;
all three half signs equal full_u - split_u;
there are exactly three choices of the three repair triangles.
```
This checks every three-point subset among the other six, all private directions (a full shared direction is excluded since the three repairs already use their three possible shared auxiliaries), and all eight signs.

## The two-dimensional selector of split levels

Group the 81 points into a 3x3 board of 3x3 tiles with labels (u,a); private v,b vary inside a tile. If a split occurs at one point of a tile then the entire tile splits: first use closure under v in one arm and then under b in the other. The split tiles are a partial matching, since a fiber permits only one split level.

* **Zero tiles.** Each fiber is full or empty and simultaneous crossing full fibers are impossible. There are just the two pure choices and 108^9 fills each.
* **One tile.** Ordinary rows and ordinary columns must have opposite full/empty assignments where they meet. Whichever arm is empty on the ordinary directions leaves its split fibers with no full points. Impossible.
* **Two tiles.** Ordinary rows and columns fix one orientation, with two choices. Say ordinary rows are full in the u-arm. Each split fiber in the a-arm then needs its three full points from the off-matching split row, fixing that entire tile. The u-arm's split fiber is full only in the unmatched u-column. Thus every split fiber has exactly three full points. Write the matching as (u,a),(u',a') and let u'' be the unmatched u. At the first matched tile the half signs must be opposite: u''-u + a'-a=0. Since u,u',u'' exhaust F_3, this is a'-a=u'-u, so the matching preserves the translation a-u. The sign at the other tile is then automatic. The reverse orientation gives the same condition. There are 3 choices of the unmatched u, 3 translations, and 2 orientations. Twelve split fibers each give three choices; three full nonsplit fibers each give 108.
* **Three tiles.** All 18 fibers split and at least three full points each are needed. The 54 unsplit points give exactly three per fiber. Each full three-point set is a whole other level, so the two off-matching orientations are the two cyclic derangements. If a=f(u) is the matched permutation and the u-arm full step is epsilon = +/-1, the a-arm full step at that tile is f(u+epsilon)-f(u). The half signs are opposite exactly if f has slope -1 over F_3. There are three such matchings and two orientations, with 3^18 local completions each.

A fill determines its boundary lines and the projective line repairing each auxiliary, so these modes and local choices do not identify different fills. Every tabulated combination glues with opposite signs and hence covers each auxiliary once. This proves the exact sum. The lower bound for the count of full projective Hamming-code fills can use independent frozen fibers of these two intersecting lines, including the new split types.

## Replays

The first check gives the rank and dependence sets for the nine half-classes in all four coordinate directions. The second checks the sign and multiplicity for one split level and three full points. The third constructs a literal minimum with 27 split words (take a=-u on the matched tiles) and checks the exact 81-point boundary and 135 triangles.

```js
function tensor(s){
 let V=[1n];for(let j=0;j<s;j++){let n=1n<<BigInt(j);V=V.flatMap(v=>[v,v<<n,v^(v<<n)]);}
 return V;
}

const p=3,m=x=>(x%3+3)%3;
const W=[];for(let u=0;u<3;u++)for(let v=0;v<3;v++)W.push([u,v,m(u+v),m(2*u+v)]);
const V=tensor(4),idx=w=>parseInt([...w].reverse().join(""),3);
const rank=L=>{const M=new Map;for(let t of L)while(t){let q=t&-t;if(!M.has(q)){M.set(q,t);break;}t^=M.get(q);}return M;};
const b=rank(W.map(w=>V[idx(w)]));
const out=[];
for(let i=0;i<4;i++){
 const A=W.map(w=>{let x=w.slice();x[i]=m(x[i]+1);let t=V[idx(x)];while(t){let q=t&-t;if(!b.has(q))break;t^=b.get(q);}return t;});
 const F=rank([...b.values(),...A]);
 const Z=[];for(let k=0;k<512;k++){let t=0n;for(let j=0;j<9;j++)if(k>>j&1)t^=A[j];while(t){let q=t&-t;if(!b.has(q))break;t^=b.get(q);}if(!t)Z.push(k);}
 out.push([i,b.size,F.size,Z]);
}
if(out.some(([i,a,b,Z])=>a!==8||b!==14||Z.length!==8))throw Error('half rank');
for(const [i,,,Z] of out)for(const t of Z)for(let a=0;a<3;a++){
const v=W.map((w,j)=>w[i]===a?(t>>j&1):-1).filter(x=>x>=0);if(new Set(v).size!==1)throw Error('half fibers');}
console.log(out);
function halfAny(){
 const ix=w=>w.reduce((s,x,i)=>s+x*3**i,0), mod=x=>(x+3)%3;
 const code=(u,v)=>[u,v,(u+v)%3,(2*u+v)%3],aux=(w,i,d)=>w.map((x,j)=>j===i?mod(x+d):x);
 const C=new Set(Array.from({length:9},(_,i)=>ix(code(Math.floor(i/3),i%3))));
 const T=[],I=Array.from({length:81},()=>[]);
 for(let i=0;i<81;i++)for(let j=0;j<4;j++)if(Math.floor(i/3**j)%3===0){
  const a=[i,i+3**j,i+2*3**j];if(a.some(z=>C.has(z)))continue;
  const m=a.reduce((z,v)=>z|1n<<BigInt(v),0n);T.push(m);a.forEach(v=>I[v].push(m));
 }
 const lookup=new Map(Array.from({length:81},(_,i)=>[1n<<BigInt(i),i])),sol=[];
 const cnt=(M)=>M===0n?1:I[lookup.get(M&-M)].reduce((s,m)=>s+((M&m)===m?cnt(M^m):0),0);
 const F=Array.from({length:6},(_,i)=>[1+Math.floor(i/3),i%3]);for(let a0=0;a0<6;a0++)for(let b0=0;b0<a0;b0++)for(let c0=0;c0<b0;c0++)for(let a=0;a<27;a++)for(let q=0;q<8;q++){
 const G=[F[c0],F[b0],F[a0]];
  const axes=[],signs=[];let M=0n;
  for(let v=0;v<3;v++){
   const i=1+Math.floor(a/3**v)%3,e=q>>v&1?1:-1;axes.push(i);signs.push(e);
   for(const d of [-1,1])M|=1n<<BigInt(ix(aux(code(...G[v]),i,d)));
   M|=1n<<BigInt(ix(aux(code(0,v),0,e)));
  }
  const n=cnt(M);if(n)sol.push({G,axes,signs,n});
 }
 return sol;
}
const A=halfAny();if(A.length!==6||A.some(({G,signs,n})=>n!==1||G.some(t=>t[0]!==G[0][0])||signs.some(t=>t!==(G[0][0]===1?1:-1))))throw Error("local fiber");
function witness(){
 const m=x=>(x%3+3)%3, pts=[];
 const ix=w=>w.reduce((s,x,i)=>s+x*3**i,0),change=(w,j,x)=>{const z=w.slice();z[j]=m(x);return z;};
 const B=new Set,lines=[], rows=Array.from({length:9},()=>new Set),cols=Array.from({length:9},()=>new Set);
 for(let u=0;u<3;u++)for(let v=0;v<3;v++)for(let a=0;a<3;a++)for(let b=0;b<3;b++){
  const w=[m(u+a),v,m(u+v),m(2*u+v),b,m(a+b),m(2*a+b)], x=m(u+a);
  const k=x===0?0:x===1?1+v:6-b;
  pts[ix(w)]=w;B.add(ix(w));lines.push([0,1,2].map(e=>ix(change(w,k,e))));
  for(const e of [-1,1]){
   const z=change(w,k,w[k]+e),i=ix(z);pts[i]=z;
   if(x===1||x===0&&e===1)rows[3*a+b].add(i);else cols[3*u+v].add(i);
  }
 }
 function pack(s,A){
  if(!s.size)return [];
  const v=s.values().next().value,w=pts[v];
  for(const k of A){
   const line=[0,1,2].map(u=>ix(change(w,k,u)));if(!line.every(u=>s.has(u)))continue;
   const q=pack(new Set([...s].filter(v=>!line.includes(v))),A);
   if(q)return [line,...q];
  }
 }
 for(const [Q,A]of [[rows,[0,1,2,3]],[cols,[0,4,5,6]]])for(const s of Q){if(s.size!==9)throw Error("aux size");const r=pack(s,A);if(!r||r.length!==3)throw Error("pack");lines.push(...r);}
 const c=new Set;for(const L of lines)for(const v of L)if(c.has(v))c.delete(v);else c.add(v);
 if(c.size!==81||!Array.from(c).every(x=>B.has(x))||new Set(lines.map(x=>x.join(","))).size!==135)throw Error("boundary");
 return {boundary:c.size,cost:lines.length};
}
console.log(witness());
```
