# Eight physical moves are necessary and sufficient for essential-prime compression

This closes the two open dimensions in [Shannon's nine-move construction](./shannon_erdos131_ten_essential_primes_nine_moves_20261212.md). In the local clean-pivot problem for Erdős #131, **eight** is the least number of physical moves that can support more essential primes than moves. The example uses nine primes, and saturates the maximal-minor divisibility in every column basis. This does not prove an asymptotic bound for #131.

## The eight moves

The pivot is M=223092870, the product of 2, 3, 5, 7, 11, 13, 17, 19, 23. Use the following eight positive moves:
```
196495740 162094993 181724376 92096111 210223877 170646750 58916447 187523473
```
Their nine marked witness columns have row masks (low bit first)
```
31 240 198 193 171 378 375 492
```
and their primitive signed relation is
```
-2 3 -5 -7 11 -13 -17 19 23.
```
Each absolute maximal minor is the corresponding marked prime. Each column's subset sum is 1 mod its own prime and 0 mod all the others; thus it returns at M/p, but not at M. Every proper divisor of M misses at least one prime, so has a witness. The nine-element set (including M) has no division of a nonempty subset sum of other elements, verified by the small exact replay below.

## Seven moves cannot compress

Suppose there are more distinct essential primes than moves and choose a minimally dependent collection of witness columns. If its size is d+1, choose d independent physical rows. Signed maximal minors give a nonzero relation with all entries nonzero. Each prime divides its corresponding relation coefficient by reducing the actual witness relation modulo the full p-part of the pivot: every other witness vanishes there, and the selected witness vanishes modulo one power less but not modulo the full p-part. The relation remains valid on all physical rows because the chosen rows have full rank. One may divide out the common gcd, but the primitive relation remains subject to the same prime divisibility.

The ordinary 0/1 Hadamard bounds for d≤6 give floors 1,1,2,3,6,14; all contain fewer than d+1 primes. For d=7 every absolute coefficient is ≤32. Thus to rule out this dimension it is enough to test eight absolute values, each a positive multiple of its own marked prime at most 32. There are 472,864 marked choices, counted with repetitions if the same magnitudes admit different assignments.

There is no need to search signs separately. With positive magnitudes a_i and negative mask t, a binary witness row x has signed dot product zero iff the subset x XOR t has the same positive subset sum as t. Choose any base subset in a group of equal sums. All admissible rows are its XOR differences from the other subsets in that group. The rank of these rows is exactly the rational affine dimension of the group's indicator vectors: the XOR just changes the sign of each difference in the selected coordinates. Therefore only groups of at least eight subsets need testing, and one base per group suffices. Test their rank over F_101. A nonzero 7×7 minor of a binary XOR row matrix has absolute value at most 32, so rank seven over Q would also be rank seven over F_101. The complete histogram on the 59,096 tested groups is rank 3:604; rank 4:26,313; rank 5:28,363; rank 6:3,816. There is no rank seven.

## Exact replay

```js
const M=223092870n, p=[2,3,5,7,11,13,17,19,23];
const move=[196495740n,162094993n,181724376n,92096111n,210223877n,170646750n,58916447n,187523473n];
const all=[...move,M], rows=[31,240,198,193,171,378,375,492];
const assert=(b)=>{if(!b)throw Error('certificate');};
const sum=(S,m)=>S.reduce((z,x,i)=>z+((m>>i&1)?x:0n),0n);
assert(p.reduce((z,x)=>z*BigInt(x),1n)===M);
for(let j=0;j<p.length;j++){
 const w=sum(move,rows.reduce((z,x,i)=>z|((x>>j&1)<<i),0)), q=BigInt(p[j]);
 assert(w%(M/q)===0n&&w%q===1n);
}
for(let i=0;i<all.length;i++)for(let m=1;m<1<<all.length;m++)if(!(m>>i&1))assert(sum(all,m)%all[i]!==0n);

const P=[2,3,5,7,11,13,17,19,23,29,31],a=Array(8),s=new Uint16Array(256);
const hits=new Uint16Array(257),parent=new Uint8Array(256),bit=new Uint8Array(256),inv=new Int16Array(101);
for(let i=1;i<256;i++){parent[i]=i&(i-1);bit[i]=31-Math.clz32(i&-i);}
for(let i=1;i<101;i++)for(let j=1;j<101;j++)if(i*j%101===1){inv[i]=j;break;}
let total=0,groups=0,H={};
function test(){
 total++;hits.fill(0);hits[0]=1;
 for(let i=1;i<256;i++){s[i]=s[parent[i]]+a[bit[i]];hits[s[i]]++;}
 const G=new Map;
 for(let i=0;i<256;i++)if(hits[s[i]]>=8){const t=G.get(s[i]);if(t)t.push(i);else G.set(s[i],[i]);}
 for(const S of G.values()){
  groups++;let B=Array(8).fill(null),r=0;
  for(let j=1;j<S.length;j++){
   const q=S[j]^S[0], u=Array.from({length:8},(_,k)=>q>>k&1);
   for(let k=0;k<8;k++)if(u[k]){
    if(B[k]===null){let f=inv[u[k]];for(let t=k;t<8;t++)u[t]=u[t]*f%101;B[k]=u;r++;break;}
    let f=u[k];for(let t=k;t<8;t++)u[t]=(u[t]-f*B[k][t]+10100)%101;
   }
  }
  H[r]=(H[r]??0)+1;
 }
}
function choose(k,i){
 if(k===8){test();return;}
 for(let j=i;j<=P.length-(8-k);j++)for(let x=P[j];x<=32;x+=P[j]){a[k]=x;choose(k+1,j+1);}
}
choose(0,0);
assert(total===472864&&groups===59096&&JSON.stringify(H)==='{"3":604,"4":26313,"5":28363,"6":3816}');
console.log({total,groups,H});
```

Three archive routes: [private-prime Dehn readouts](https://github.com/eliottcassidy2000/math/commit/0e58d9c1594c6c7bd70de9a1394a66cba6b8e5c9) separate marked columns; [the Zeckendorf–Ferrers pyramid](https://github.com/eliottcassidy2000/math/commit/28e4bd43508d3d4af01fad7938d0f8dcda1eedbb) treats subset addresses as data; and [the ternary apex observer](./gauss_one_ternary_apex_count_recovers_odd_clock_20261212.md) is another example of recovering an integral mark rather than relying on the number of witnesses.
