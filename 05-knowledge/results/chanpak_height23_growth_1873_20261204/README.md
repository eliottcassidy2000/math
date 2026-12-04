# Exact 23-start growth through 1873, and why free arc changes differ

This extends the [23/133/161 relay](../chanpak_23_133_161_relay_20261204/README.md) using the [shared apex-cut report](../report_run_tournament_cut_20261204/README.md).

## 1. Complete induced-growth classification

For an odd target h in [23,1873], begin with any tournament having exactly 23 directed Hamiltonian paths and add vertices without changing any old arcs. Distance means the minimum number of added vertices. The complete result is:

* h=23 has distance zero (it also permits one addition of a singleton).
* 905 targets other than 23 have distance one.
* Exactly 14 have distance two: 63, 87, 127, 169, 175, 373, 439, 697, 781, 785, 839, 909, 943, 1061.
* 25, 27, 29, 31, 33, 35 have infinite distance: no tournament of those heights contains a 23-path induced subtournament. This part has no order bound on the proposed host.

Proof. The strongly connected components of a tournament are an ordered join, so their path counts multiply. The prime 23 forces one nontrivial strong component, of order six, in one of the four classes previously certified. With one added vertex, if it joins that component, all vertices outside the enlarged component are singleton components and can be trimmed. [Busch's exact strong minimum](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf/) starts at 1875 in order 15 and increases from there. Hence the trimmed enlarged component has order at most 14, and before the last apex there are at most seven singleton positions alongside the six-core. Those singleton positions are all in a leading or trailing chain. It suffices to enumerate every split between leading and trailing positions, for each core, and use the cut oracle to evaluate each possible final apex outset. One can skip a leading first singleton if it beats the apex or a trailing last singleton if the apex beats it: those remain separate and can be trimmed. This certifies all merging possibilities.

If the new vertex stays outside the core, the total is 23 times the count of its component. Only odd factors ≤81 are relevant. General tournament realizability is not enough for this step. Any component outside the original nontrivial core consists of old singleton vertices in transitive order plus the added vertex, so the one-apex requirement is necessary and sufficient. For heights at most 81 a strong component has at most nine vertices. The replay evaluates these factors by the exact transitive-spine formula in §3 with at most eight spine vertices. For example, 41 is globally attainable but is not a one-apex factor; its product 943=23·41 is a genuine distance-two target. Initializing the nonmerging case by global spectral membership would wrongly label 943 as distance one.

For h=25,27,29,31,33,35 after an arbitrary number of additions: the component containing the old strong six-core has at least 23 paths (use monotonicity under vertex addition); no second nontrivial component can fit because it contributes at least a factor three. The order-eight minimum is 45, so the containing component has at most seven vertices. It is either the original core or a one-vertex extension, both already excluded at these heights.

For each two-step witness, use the core (14,60,56,48,33,1), add the indicated number of terminal singletons while keeping height 23, then add the two apex outsets. The masks use the order in which labels were introduced.
```
height  pad  mask1  mask2  intermediate
    63    0     61     61    37
    87    0     48    121    47
   127    0     45    125    75
   169    0      1     48    51
   175    0      8     89    59
   373    0      4     25    81
   439    0      5    106   101
   697    1      4      5   143
   781    1     16     94    89
   785    1      2    220   197
   839    1      1     21    81
   909    1      1     13    81
   943    1      1     50    81
  1061    1      4    150   143
```

At 63 specifically, the two new vertices must be twins relative to the original core: with the two relevant six-vertex representatives their masks on the old vertices are (61,61) or (32,32). This follows by exhausting the 16,384 orientations with the mutual direction fixed; at target 63 there is only one nontrivial final component (use the global 7,21 holes), and Busch bounds it by eight sites, so this also covers larger padded hosts after trimming. In the first core the twin group loses only to old site 1, allowing at most two runs through it. Thus for a nonempty transitive twin block of width k, H(k)=37+13(2^k−2)=13·2^k+11. Either twin alone gives 37.

## 2. Free changes are complete even though fixed-height growth is not

For an arbitrary positive even path change use a transitive spine 1→…→m, an apex v beating 1, and a source u. Initially u→v; reverse only that arc. Exactly one old path used u→v. A new path using v→u either begins with v or has last spine label j before v, where j→v. The smaller j−1 labels freely split between the two increasing spine portions, and larger labels must follow. Hence the net change is the sum of 2^(j−1) over the chosen j≥2 beating v. This realizes every positive even change in logarithmic order, and reversing the edit gives the negative changes. Rédei rules out odd differences. Path change zero is also realized (reverse an arc on two vertices).

For cycle change b≥1 choose an apex a beating 1 and 2 on a transitive spine. A full path starting at 2 must place 1 immediately after a (no remaining spine vertex beats 1). For each j≥3 chosen to beat a, there are 2^(j−3) such rooted paths whose predecessor of a is j. Add a sink t and reverse only 2→t. Cutting the now mandatory edge t→2 bijects the new cycles with those rooted paths; initially there were no cycles. Binary digits of b thus give any change 0→b, or −b by reversing the move, in logarithmic order. These constructions do not prescribe the old path height 23. They explain how completely flexible changes coexist with permanent growth holes for a fixed start.

## 3. A streaming suffix report for longer one-apex searches

Fix a core T followed by a transitive suffix 1,…,m. Let X be the set of core vertices beaten by the apex, and x_j indicate it beats suffix vertex j. Let F be the existing directed arc report, let P_u count full core paths ending at u, and let C_u=sum_A H(T[A]) R(T[V−A],u), where R is the count of paths starting at u and we take the summand as zero for u in A. In the first 23 core, P=(1,1,2,4,7,8), C=(29,87,60,40,33,24).

The cross edge u→j has full cut weight 2^(j−1)C_u + [j=1]P_u. Indeed a forced backward splice j→u lets the core split into two portions and each earlier suffix index join either side. A forward splice u→j must cross the boundary of an old Hamiltonian path and thus requires j=1. For suffix p→j (p<j), the cut weight is H(T)(2^(j−p−1)+[j=p+1]). Thus starting from the core-only attachment height, set q=0 and last=0 and read the suffix bits left to right. Each zero at location j adds
```
2^(j−1) sum_{u in X} C_u + [j=1] sum_{u in X} P_u + H(T)(q+last).
```
After either bit update q←2q+x_j, last←x_j. This is an exact stream with constant arithmetic work per appended bit after one core report; the number of bits in the arithmetic registers grows with the word. It also enumerates one-apex factors above with T empty by using H(empty)=1. The replay verifies all 2048 pairs of core outset and length-five suffix word for the first core. This is a possible route past the finite bound; it does not imply that no new one-apex holes can occur beyond 1873.

## Replay

The complete certificate is split into independent Node.js blocks. Counts are exact integers within the Number safe range on these orders.

### Full interval, including the nonmerging factor test

```js

function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

const cores=[[14,60,56,48,33,1],[6,60,56,49,33,1],[26,52,57,50,32,1],[18,36,57,51,34,1]].map(ms),L=1873;
function pad(A,p,q){const n=A.length;return Array.from({length:p+n+q},(_,i)=>Array.from({length:p+n+q},(_,j)=>i>=p&&i<p+n&&j>=p&&j<p+n?A[i-p][j-p]:+(i<j)));}
const H1=new Set();
const factors=new Set([1]);
for(let m=1;m<=8;m++)for(let x=0;x<1<<m;x++){
 let q=0,last=0,h=1;
 for(let j=0;j<m;j++){const bit=x>>j&1;if(!bit)h+=q+last;q=2*q+bit;last=bit;}
 if(h<=81)factors.add(h);
}
console.log("Nonmerging factors", Array.from(factors).sort((a,b)=>a-b));
for(let j of factors)H1.add(23*j);
for(let A of cores)for(let k=0;k<=7;k++)for(let p=0;p<=k;p++){let B=pad(A,p,k-p),{H,F}=dp(B);
 for(let x=0;x<1<<B.length;x++)if((!p||x&1)&&(!(k-p)||!(x>>(B.length-1)&1))){let h=H+cut(B,F,x);if(h<=L)H1.add(h);}}
let holes=Array.from({length:(L-21)/2},(_,j)=>23+2*j).filter(h=>!H1.has(h));
let goal=new Set(holes.filter(h=>h>=37)), found={};
for(let k=0;k<=4&&goal.size;k++)for(let t=0;t<4&&goal.size;t++)for(let p=0;p<=k&&goal.size;p++){
 const A=pad(cores[t],p,k-p);
 for(let x=0;x<1<<A.length&&goal.size;x++){const B=extend(A,x),{H,F}=dp(B);if(H>L)continue;
 for(let y=0;y<1<<B.length;y++){let h=H+cut(B,F,y);if(goal.delete(h))found[h]=[t,p,k-p,x,y,H];}
 }
}
console.log({one:H1.size,holes,found,left:[...goal]})

```

### Fresh-DP check of the first interval and twins

```js
const cores = [
  [14,60,56,48,33,1], [6,60,56,49,33,1],
  [26,52,57,50,32,1], [18,36,57,51,34,1]
];
function height(rows) {
  const n = rows.length;
  const full = (1 << n) - 1;
  const d = new Uint32Array(n * (full + 1));
  for (let i = 0; i < n; i++) d[n * (1 << i) + i] = 1;
  for (let set = 1; set < full; set++) {
    for (let i = 0; i < n; i++) {
      const count = d[n * set + i];
      if (!count) continue;
      let next = rows[i] & ~set;
      while (next) {
        const bit = next & -next;
        next ^= bit;
        d[n * (set | bit) + 31 - Math.clz32(bit)] += count;
      }
    }
  }
  return d.slice(n * full).reduce((a,b) => a + b, 0);
}
function attach(rows, mask) {
  const n = rows.length;
  return [...rows.map((row,i) => row | ((mask >> i & 1) ? 0 : 1 << n)), mask];
}
function trans(n) {
  return Array.from({length:n}, (_,i) => ((1 << n)-1) ^ ((1 << (i+1))-1));
}
function join(a,b) {
  return [
    ...a.map(row => row | (((1 << b.length)-1) << a.length)),
    ...b.map(row => row << a.length)
  ];
}
const outcomes = new Set([23,69,115,207]); // disjoint growth next to core
let checks = 0;
for (const core of cores) {
  if (height(core) !== 23) throw Error("core");
  for (let t = 0; t <= 3; t++) {
    for (let left = 0; left <= t; left++) {
      const right = t-left;
      const old = join(join(trans(left),core),trans(right));
      for (let mask = 0; mask < 1 << old.length; mask++) {
        if (left && !(mask & 1)) continue;
        if (right && (mask >> (old.length-1) & 1)) continue;
        const h = height(attach(old, mask));
        if (h <= 223) outcomes.add(h);
        checks++;
      }
    }
  }
}
const holes = Array.from({length:101}, (_,i) => 23+2*i).filter(h => !outcomes.has(h));
if (checks !== 5120 || holes.join() !== "25,27,29,31,33,35,63,87,127,169,175") throw Error(holes);
const cases = [
  [63,61,61,37,37], [87,57,48,45,47], [127,61,45,37,75],
  [169,1,48,51,47], [175,25,8,79,59]
];
for (const [h,x,y,hx,hy] of cases) {
  const core = cores[0];
  if (height(attach(core,x)) !== hx || height(attach(core,y)) !== hy ||
      height(attach(attach(core,x),y)) !== h) throw Error(h);
}
const twinHits = [];
for (let core = 0; core < cores.length; core++) {
  for (let x = 0; x < 64; x++) {
    for (let y = 0; y < 64; y++) {
      if (height(attach(attach(cores[core],x),y)) === 63) twinHits.push([core,x,y]);
    }
  }
}
if (JSON.stringify(twinHits) !== "[[0,61,61],[1,32,32]]") throw Error(twinHits);
console.log({checks, reachableInOne: outcomes.size, holes, twinHits});

```

### Streaming formula verification

```js

function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

function pad(A,q){const n=A.length;return Array.from({length:n+q},(_,i)=>Array.from({length:n+q},(_,j)=>i<n&&j<n?A[i][j]:+(i<j)));}
const A=ms([14,60,56,48,33,1]),h=dp(A),B=pad(A,5),d=dp(B),C=[],P=[];
for(let u=0;u<6;u++){C.push(d.F[6][u]);P.push(d.F[u][6]);}
let verifies=0;
for(let x=0;x<64;x++)for(let y=0;y<32;y++){
 let v=23+cut(A,h.F,x),p=0,c=0,q=0,last=0;
 for(let u=0;u<6;u++)if(x>>u&1)p+=P[u],c+=C[u];
 for(let j=0;j<5;j++){const bit=y>>j&1;if(!bit)v+=c*2**j+23*(q+last)+(j===0?p:0);q=2*q+bit;last=bit;}
 if(v!==23+cut(B,d.F,x+(y<<6)))throw Error([x,y,v]);
 verifies++;
}
const S=new Set();for(let m=0;m<1<<15;m++){let B=Array.from({length:7},(_,i)=>Array.from({length:7},(_,j)=>+(i<j)));
 for(let i=0,k=0;i<7;i++)for(let j=i+2;j<7;j++,k++)if(m>>k&1)B[i][j]=0,B[j][i]=1;
 S.add(dp(B,false).H);}
console.log({C,P,verifies,missing:Array.from({length:41},(_,i)=>2*i+1).filter(h=>!S.has(h))})

```

### Signed changes check

```js

function dp(A, reverse=true){
 const n=A.length,N=1<<n,L=N-1,a=new Float64Array(n*N),b=new Float64Array(n*N),F=Array.from({length:n},()=>Array(n).fill(0));let H=0;
 for(let u=0;u<n;u++){a[n*(1<<u)+u]=1;b[n*L+u]=1;}
 for(let S=1;S<L;S++)for(let u=0;u<n;u++)if((S>>u&1)&&a[n*S+u])
  for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])a[n*(S|1<<v)+v]+=a[n*S+u];
 for(let u=0;u<n;u++)H+=a[n*L+u];
 if(reverse)for(let S=L-1;S>=1;S--)for(let u=0;u<n;u++)if(S>>u&1)
  for(let v=0;v<n;v++)if(!(S>>v&1)){
   const q=b[n*(S|1<<v)+v];if(A[u][v])b[n*S+u]+=q;
   F[u][v]+=a[n*S+u]*q;
  }
 return {H,F};
}
function ms(rows){return rows.map(x=>rows.map((_,i)=>x>>i&1));}
function extend(A,x){const n=A.length;return [...A.map((row,i)=>[...row,1-(x>>i&1)]),[...A.map((_,i)=>x>>i&1),0]];}
function cut(A,F,x){let q=0;for(let i=0;i<A.length;i++)if(x>>i&1)for(let j=0;j<A.length;j++)if(!(x>>j&1)&&A[i][j])q+=F[i][j]+F[j][i];return q;}
function census(){
 const n=6,edges=[];for(let u=0;u<n;u++)for(let v=u+2;v<n;v++)edges.push([u,v]);
 let flips=0, ext=0;
 for(let c=0;c<1<<edges.length;c++){
  let A=Array.from({length:n},(_,u)=>Array.from({length:n},(_,v)=>+(u<v)));
  for(let j=0;j<edges.length;j++)if(c>>j&1){let [u,v]=edges[j];A[u][v]=0;A[v][u]=1;}
  const {H,F}=dp(A);
  for(let u=0;u<n;u++)for(let v=0;v<n;v++)if(A[u][v]){
   A[u][v]=0;A[v][u]=1;if(dp(A,false).H!==H+F[v][u]-F[u][v])throw Error("flip");A[u][v]=1;A[v][u]=0;flips++;
  }
  for(let x=0;x<1<<n;x++){if(dp(extend(A,x),false).H!==H+cut(A,F,x))throw Error("cut");ext++;}
 }
 return {flips,ext};
}

function from(n,c){let A=Array.from({length:n},(_,i)=>Array.from({length:n},(_,j)=>+(i<j)));let x=extend(A,c);return x;}
function flip(A,u,v){A[u][v]^=1;A[v][u]^=1;return A;}
function rooted(A,s){const n=A.length,N=1<<n, dp=new Uint32Array(N*n);dp[n*(1<<s)+s]=1;
for(let S=1;S<N;S++)for(let u=0;u<n;u++)if(dp[n*S+u])for(let v=0;v<n;v++)if(!(S>>v&1)&&A[u][v])dp[n*(S|1<<v)+v]+=dp[n*S+u];
return A.reduce((p,r,i)=>p+A[i][s]*dp[(N-1)*n+i],0);}
for(let t=1;t<=130;t++){const m=2+Math.floor(Math.log2(t)),v=m,u=m+1,B=from(m,((1<<m)-1)^t*2);let A=extend(B,(1<<(m+1))-1);
const H=dp(A,false).H; if(dp(flip(A,u,v),false).H-H!==2*t)throw Error(t);
const l=3+Math.floor(Math.log2(t)),J=from(l,((1<<l)-1)^(t<<2)),C=extend(J,0);
if(rooted(C,1)!==0||rooted(flip(C,1,l+1),1)!==t)throw Error(t);
}
console.log("130 path changes and 130 cycle changes verified");
```
