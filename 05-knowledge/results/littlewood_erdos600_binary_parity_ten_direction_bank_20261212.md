# A minimum ten-direction parity bank for binary affine-polar covers

**Exact finite theorem.** A triangle-flat binary voltage on the 81-point affine-polar base is determined up to gauge by the parity of its six old routes across all the gaps in ten specified nonsingular directions. No set of nine complete directions suffices. Arbitrary individual gap readings, without the complete-direction constraint, need exactly 460 independent bits. This is an identification theorem, not an exclusion of binary traps: in a trap a witnessed nonzero parity means a balanced $3+3$ gap, not an eligible insertion.

## Fourier reduction

Take $X=\mathbb F_3^4$, $Q(a,b,c,d)=ab+c^2+d^2$, and pick one orientation $u$ on each of the ten singular lines. A binary voltage assigns a bit $f_u(x)$ to $x\to x+u$, with the inverse edge having the same bit. Flatness gives $f_u(x)+f_u(x+u)+f_u(x+2u)=0$. Let $P_w(x)$ be the XOR of the six route bits from $x$ to $x+w$. Gauge changes add the same endpoint bit to all six terms, so $P_w(x)$ is gauge-invariant. A complete direction observes all 81 such parities: the three steps along any translate of its line traverse each of the three gap pairs once.

Extend scalars to $\mathbb F_4=\mathbb F_2[\omega]$, $\omega^2+\omega+1=0$. Since the translation group has odd order its characters diagonalize all of these equations. At frequency $b$ let $\chi_b(x)=\omega^{b\cdot x}$ and $f_u(x)=c_u\chi_b(x)$. The coefficient $c_u$ is killed when $b\cdot u=0$, because the line constraint then has coefficient 1 in characteristic 2, and free otherwise. At every nonzero frequency the gauge vector has entries $1+\chi_b(u)$ and may clear the first active coordinate. At frequency zero no coefficients survive. For frequencies modulo sign, the exact active counts after gauge are dimension 8 at ten frequencies and dimension 5 at thirty. The total binary class dimension is $2(10\cdot8+30\cdot5)=460$. Taking one of a conjugate pair loses no rank.

Put $c_s=\chi_b(s)c_{-s}$ for a reversed orientation $s$ (its opposite is among the chosen $u$). At frequency $b$, direction $w$ gives one linear form
$$
\sum_{s+t=w}(c_s+\chi_b(s)c_t),
$$
where the sum runs over the six ordered singular routes. Thus a direction set works precisely when those rows span at every frequency. All field operations in the replay below use two-bit elements. Rows of a fixed direction are not independent in the original vertex chart: direct binary elimination gives rank 64 for each direction, and the ten directions `[4,5,9,10,11,31,37,38,42,50]` give successive increments `[64,64,50,64,32,50,52,46,14,24]` when constrained to triangle-flat, gauge-normalized voltages. Integer indices use base-3 coordinate digits, low digit first.

## Exact optimality and use for traps

The search enumerates increasing sets of directions. Each row can increase a frequency rank by at most one. A partial set is rejected only if even adding one rank for every remaining direction would miss a frequency's target. Pivots are inserted and rolled back exactly; the search is exhaustive without a random step. It reaches no solution at sizes 8 or 9 and finds the ten-direction bank above; fewer than eight are excluded by the eight-dimensional frequency. The exact counts of recursive nodes entered at sizes 8 and 9 are 18,142 and 481,173 respectively. Ranks over $\mathbb F_4$ reflect binary injectivity because extension of scalars preserves rank. Once the full binary readings have rank 460, any basis supplies exactly 460 individual measurements, also optimal by dimension.

Thus a connected trap must already have a $3+3$ gap within the ten-direction bank (indeed, within any selected bit basis from it). A proof of unrestricted escape still has to use the actual $0,3,6$ constraints at the gaps, not just force a nonzero parity. The [hyperplane-invariant double-cover theorem](https://github.com/eliottcassidy2000/each-problem/blob/ce7a57fd1fae13ff62646ca6382a47ad8a0d5b82/erdos-600/binary-cover-translation-hyperplane-escape.md) provides an escape in a restricted class; this bank has no symmetry assumption on the voltage.

## Exact replay

```js
const instance = ()=>{
const v=i=>[1,3,9,27].map(j=>Math.floor(i/j)%3), V=Array.from({length:81},(_,i)=>v(i));
const G=V.map((x,i)=>V.map((y,j)=>{const [a,b,c,d]=x.map((t,k)=>t-y[k]);return i!==j && (a*b+c*c+d*d)%3===0;}));const enc=r=>r.reduce((x,b,i)=>x+((b+6)%3)*3**i,0),a=(x,y)=>enc(V[x].map((z,i)=>z+V[y][i])),neg=x=>enc(V[x].map(z=>-z)), dot=(x,y)=>V[x].reduce((s,z,i)=>s+z*V[y][i],0)%3, mark=s=>[1,2,3][s], mul=(a,b)=> (a&1?b:0)^ (a&2?[0,2,3,1][b]:0);
const U=G[0].flatMap((b,i)=>b?[i]:[]).filter(i=>i<neg(i)), W=V.flatMap((_,i)=>i&&i<neg(i)&&!G[0][i]?[i]:[]);
const pool=[];for(let b=1;b<81;b++){if(b>neg(b))continue;const inds=U.filter(u=>dot(u,b)).slice(1);
let rows=[]; for(const w of W){let row=0;function add(s,c){let idx=inds.indexOf(Math.min(s,neg(s)));if(idx<0)return;if(s>neg(s))c=mul(c,mark(dot(s,b)));row^=c<<(2*idx);}
for(const s of U.flatMap(u=>[u,neg(u)])){const t=a(w,neg(s));if(!G[0][t])continue;add(s,1);add(t,mark(dot(s,b)));}rows.push(row);}pool.push({b,d:inds.length,rows});}
function rank(rows,d,idx){const P=new Uint32Array(d);let r=0;for(const j of idx){let v=rows[j];while(v){const k=(31-Math.clz32(v))>>1,c=(v>>(2*k))&3,p=P[k];if(!p){P[k]=v;r++;break;}const c1=(p>>(2*k))&3;if(c===c1){v^=p;continue;}const z=mul(c,[0,1,3,2][c1]);let h=0;for(let i=0;i<=k;i++)h|=mul((p>>(2*i))&3,z)<<(2*i);v^=h;}}return r;}
const profile=idx=>pool.map(({d,b,rows})=>[b,d,rank(rows,d,idx)]);return {W,pool,profile,rank};
};
const search = (W,pool,K)=>{
const mul=(a,b)=>(a&1?b:0)^(a&2?[0,2,3,1][b]:0), inv=[0,1,3,2];
pool=pool.slice().sort((a,b)=>b.d-a.d);const p=pool.map(({d})=>new Uint32Array(d)), r=new Uint8Array(pool.length), mark=Array.from({length:K},()=>new Int8Array(pool.length)), chosen=[];
let nodes=0;function walk(start,level){nodes++;if(level===K)return chosen.map(i=>W[i]);for(let j=start;j<=W.length-(K-level);j++){
let m=0,ok=true;for(;m<pool.length;m++){const {d,rows}=pool[m];const z=mark[level];z[m]=-1;if(r[m]>=d)continue;let v=rows[j];while(v){const k=(31-Math.clz32(v))>>1,c=(v>>(2*k))&3,a=p[m][k];if(!a){if(c!==1){let h=0;for(let i=0;i<=k;i++)h|=mul((v>>(2*i))&3,inv[c])<<(2*i);v=h;}p[m][k]=v;r[m]++;z[m]=k;break;}if(c===1){v^=a;continue;}let h=0;for(let i=0;i<=k;i++)h|=mul((a>>(2*i))&3,c)<<(2*i);v^=h;}if(r[m]+K-level-1<d){ok=false;m++;break;}}
if(ok){chosen.push(j);const out=walk(j+1,level+1);if(out)return out;chosen.pop();}
for(let i=0;i<m;i++){const k=mark[level][i];if(k>=0){p[i][k]=0;r[i]--;}}}return null;}
const sol=walk(0,0);return {K,sol,nodes};};
const {W,pool,profile} = instance();
for (const k of [8,9,10]) console.log(search(W,pool,k));
const cert = [4,5,9,10,11,31,37,38,42,50];
if (profile(cert.map(x=>W.indexOf(x))).some(([b,d,r])=>d!==r))
  throw Error("bank does not span");
```
