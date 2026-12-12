# Sparse residue lifts give fewer than three selector axes per bit

The [compact affine modules](euler_gilbreath_compact_affine_tensor_selector_20261212.md) and [uniform five-move selector](hadamard_gilbreath_selector_uniform_mixed_radix_320_20261212.md) provide the physical moves; this note only accelerates the address compiler. Every move adds six axes and at most nineteen flags. Use multiply-add packets
`(1,1),(1,2),(1,3),(2,1),(2,2),(2,3),(3,1),(3,11),(4,1),(4,10),(5,9),(6,8),(9,5),(10,4)`.

For **every** sufficiently large target N there is a packet of k<=14 moves with multiplier P obeying **P^20 >= 2^(41k)**. Its predecessor is a positive integer. Recursion thus gives at most **(120/41) log_2 N + O(1)** axes and **(380/41) log_2 N + O(1)** flags. The proof is finite and uses no real logarithm in its checks.

## Address recurrence

For a modulus d and k moves, let F(d,k,r) be the maximum multiplier among length-k packets whose multiplier divides d and whose offset is r mod the multiplier. Use 0 for no packet and F(d,0,r)=1. A physical move (s,m) contributes s times the child at modulus d/s and residue (r-m)/s, provided both d and r-m are divisible by s. Thus all feasible words are retained for the existence test, and larger multiplier dominates smaller multiplier at a fixed k. While recovering one witness, carry the *absolute* offset C as well: adjoining an outer move sends C to sC+m, not merely a residue class. In a packet of k<=14 moves we have 0<=C<=154P. Because P divides the final finite modulus, N above 155 times that modulus implies a positive predecessor. Smaller targets are handled by the original binary selector and contribute only the fixed (O(1)) term.

Begin at d=1,296,000. Among its residues **258** have no qualifying packet. Instead of increasing the modulus for all residues, refine only those 258 classes by thirtyfold lifts. This leaves **18**, then **8**, then **0**. The longest selected packet across all stages has at most 14 moves. The final clock is 34,992,000,000, but only 240 classes needed checking on it.

The smaller certificates are also retained: using the inequality P>=4^k, the initial list has 13 classes, the first lift has three, and the second finishes. Intermediate slope 81/40 leaves 22, then three, then zero. All are exact finite upper bounds, not an optimality assertion.

## Replay

```js
const pairs=[[2,1],[2,2],[2,3],[3,1],[3,11],[4,1],[4,10],[5,9],[6,8],[9,5],[10,4],[1,1],[1,2],[1,3]];
const L=1296000;
function threshold(d,k) {
  let goal=2n**BigInt(41*k), lo=1, hi=d+1;
  while(lo<hi) {
    let m=Math.floor((lo+hi)/2);
    if(BigInt(m)**20n>=goal) hi=m; else lo=m+1;
  }
  return lo;
}
const divisors=[];
for(let d=1;d*d<=L;d++)if(L%d===0){divisors.push(d);if(d*d!==L)divisors.push(L/d);}
let prev=null,good=new Uint8Array(L);
for(let k=1;threshold(L,k)<=L;k++) {
  let next=new Map;
  for(let d of divisors) {
    let F=new Uint32Array(d);
    for(let [s,m] of pairs)if(d%s===0) {
      let q=d/s,Q=prev?.get(q),r=m%d;
      for(let t=0;t<q;t++){
        let p=s*(Q?Q[t]:1);
        if(p>F[r])F[r]=p;
        r+=s;if(r>=d)r-=d;
      }
    }
    next.set(d,F);
  }
  prev=next;
  let F=next.get(L),t=threshold(L,k);
  for(let j=0;j<L;j++)if(F[j]>=t)good[j]=1;
}
let R=[];
for(let r=0;r<L;r++)if(!good[r])R.push(r);
if(R.length!==258)throw Error("initial exceptions");
let M=new Map,d=L,kmax=0;
function f(r,d,k) {
  if(!k)return 1;
  let key=d+","+k,S=M.get(key);
  if(!S)M.set(key,S=new Map);
  if(S.has(r))return S.get(r);
  let b=0;
  for(let [s,m] of pairs)if(d%s===0&&(r-m)%s===0){
    let q=d/s,t=(r-m)/s;
    if(t<0)t=(t%q+q)%q;
    b=Math.max(b,s*f(t,q,k-1));
  }
  S.set(r,b);return b;
}
for(let expected of [18,8,0]){
  let D=d*30,S=[],T=[];
  for(let k=1;threshold(D,k)<=D;k++)T[k]=threshold(D,k);
  for(let r of R)for(let a=0;a<30;a++){
    let v=r+a*d,k=1;
    while(k<T.length&&f(v,D,k)<T[k])k++;
    if(k===T.length)S.push(v);else kmax=Math.max(kmax,k);
  }
  if(S.length!==expected)throw Error("exception count");
  R=S;d=D;
}
if(kmax!==14||R.length)throw Error("cutoff");
console.log("All addresses resolve with k <= 14.");
```

## Additional literal portable packets

The compact module replay can also check these seven packets. Each record lists boundary words U, full minimum axis words Y, and the entrance and exit pairs. As before the exit is a unique event outside the short entrance mode.

```json
{"1,1":{"U":["0000","0011","1002","1021","2100","2111","2201","2210","2222"],"Y":[[0,0,3,2,1,1,2,2,3],[0,0,3,2,1,1,3,3,2]],"in":["2201",2],"out":["2210",3]},"1,2":{"U":["0000","0011","1002","1021","2001","2100","2121","2210","2222"],"Y":[[0,2,3,0,0,1,1,2,3],[0,0,3,2,2,1,1,2,3],[3,2,0,0,3,1,1,2,3]],"in":["0000",3],"out":["0011",0]},"1,3":{"U":["0000","0011","1001","1100","1121","1210","1222","2010","2021","2111","2122","2201","2220"],"Y":[[0,2,0,1,1,2,3,2,0,2,3,1,1],[0,0,2,1,1,2,3,2,1,1,3,2,1],[0,0,2,1,1,2,3,2,2,2,3,1,1],[0,0,2,1,1,2,3,2,3,1,1,2,3]],"in":["0011",2],"out":["2021",1]},"2,3":{"U":["0000","0011","1100","1111","1202","1221","2001","2012","2102","2110","2211","2222"],"Y":[[0,1,1,0,3,2,3,1,1,3,0,2],[0,0,1,1,3,2,3,1,1,3,1,2],[0,1,1,0,3,2,3,2,2,3,0,1],[0,0,1,1,3,2,3,2,2,3,1,1],[0,0,1,1,3,2,3,3,1,1,3,2]],"in":["0011",1],"out":["2012",3]},"3,1":{"U":["0000","0011","1001","1100","1121","1210","1222","2010","2021","2111","2122","2201","2220"],"Y":[[0,2,0,1,1,2,3,2,0,2,3,1,1],[0,0,2,1,1,2,3,2,1,1,3,2,1],[0,0,2,1,1,2,3,2,2,2,3,1,1],[0,0,2,1,1,2,3,2,3,1,1,2,3]],"in":["0011",0],"out":["1001",0]},"4,10":{"U":["0000","0111","1001","1022","1110","1212","2002","2010","2101","2112","2200","2211","2222"],"Y":[[3,3,0,2,0,1,0,1,1,0,2,2,3],[3,3,0,2,0,1,0,1,1,0,3,3,2],[3,0,0,2,3,1,0,1,1,3,2,2,3],[3,0,0,2,3,1,0,1,1,3,3,3,2],[3,0,0,2,3,1,0,3,1,1,3,1,2],[0,3,3,2,0,1,1,1,3,0,1,3,2],[0,0,3,2,3,1,1,1,3,3,1,3,2],[0,0,3,2,3,1,1,3,3,1,1,1,2],[0,0,3,2,3,1,2,3,3,2,1,1,1],[0,3,3,2,0,1,3,1,1,0,2,2,3],[0,3,3,2,0,1,3,1,1,0,3,3,2],[0,0,3,2,3,1,3,1,1,3,2,2,3],[0,0,3,2,3,1,3,1,1,3,3,3,2],[0,0,3,2,3,1,3,3,1,1,3,1,2]],"in":["2200",2],"out":["2002",2]},"5,9":{"U":["0000","0111","1001","1022","1110","1212","2002","2010","2101","2112","2200","2211","2222"],"Y":[[3,3,0,2,0,1,0,1,1,0,2,2,3],[3,3,0,2,0,1,0,1,1,0,3,3,2],[3,0,0,2,3,1,0,1,1,3,2,2,3],[3,0,0,2,3,1,0,1,1,3,3,3,2],[3,0,0,2,3,1,0,3,1,1,3,1,2],[0,3,3,2,0,1,1,1,3,0,1,3,2],[0,0,3,2,3,1,1,1,3,3,1,3,2],[0,0,3,2,3,1,1,3,3,1,1,1,2],[0,0,3,2,3,1,2,3,3,2,1,1,1],[0,3,3,2,0,1,3,1,1,0,2,2,3],[0,3,3,2,0,1,3,1,1,0,3,3,2],[0,0,3,2,3,1,3,1,1,3,2,2,3],[0,0,3,2,3,1,3,1,1,3,3,3,2],[0,0,3,2,3,1,3,3,1,1,3,1,2]],"in":["0000",3],"out":["2002",2]}}
```
