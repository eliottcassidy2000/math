# Exact zero-transport census on overlapping Gilbreath cones

[Shannon's unordered overlap tree](https://github.com/eliottcassidy2000/math/blob/eee7d90da00116d73f93d093596f87790fedf74b/research/shannon-gilbreath-unordered-overlap-tree-rigidity-and-transport.md) retains named leaves and only forgets child order. The tree of a word of length n determines it up to reversal, with the two alternating phases also identified for odd n≥3. Here is the exact count for offset k with 1≤k<n. These are the structural zeros in the proposed K-offset distance bank, not all scalar zeros.

Let N=n+k and let q be the alphabet size. Compare the length-n prefix and suffix of a length-N word. Their tree classes agree exactly on the union of three mechanisms:

1. Equal prefixes and suffixes: the full word is k-periodic, with q^k choices.
2. Reversed prefixes and suffixes: the full word is palindromic, with q^ceil(N/2) choices. Indeed the constraint covers every reflected pair because the two overlapping intervals cover the word.
3. Opposite alternating phases: the full word alternates on two distinct letters (the overlap fixes phase). This gives q(q−1) words only for odd n and odd k. Then N is even, and those words are neither palindromic nor k-periodic.

The overlap of the first two mechanisms is reflection on the k cyclic residue slots. Reflection sends i to N−1−i mod k. Write f for the number of solutions of 2i=N−1 mod k: f=1 for odd k, f=2 for even k and odd N, and f=0 otherwise. The reflection fixes f slots and pairs the rest. Thus the exact census is

    q^k + q^ceil(N/2) − q^((k+f)/2) + [n,k both odd] q(q−1).

A uniform q-color input therefore gives structural-zero probability equal to this count divided by q^N. For any fixed lag its order is q^(-floor(N/2)); zero transport on a fixed-radius bank is exponentially rare in the uniform full-support word model. This does not model actual prime gaps or later numeric rows. For binary n=7 the counts at k=1,...,6 are 18,32,38,72,90,176, out of 256,512,1024,2048,4096,8192. At k=1 the general expression reduces to q^ceil((n+1)/2) plus the two-phase correction.

## Replay

```js
let checks=0, cases=0;
for(let q of [2,3,4]){
 let a=Int32Array.from({length:q},(_,i)=>i);
 for(let n=2;n<=(q===2?13:q===3?8:6);n++){
  let h=a.length,m=h*q,d=new Map(),b=new Int32Array(m);
  for(let i=0;i<m;i++){
   let x=a[Math.floor(i/q)],y=a[i%h],key=Math.min(x,y)+","+Math.max(x,y);
   if(!d.has(key))d.set(key,d.size);
   b[i]=d.get(key);
  }
  a=b;
  for(let k=1;k<n&&q**(n+k)<=500000;k++){
   let N=n+k,Z=q**k,count=0;
   for(let i=0;i<q**N;i++)count+=+(a[Math.floor(i/Z)]===a[i%m]);
   const f=k%2?1:(N%2?2:0);
   const expected=Z+q**Math.ceil(N/2)-q**((k+f)/2)+(n%2&&k%2?q*(q-1):0);
   if(expected!==count)throw Error([q,n,k,count,expected]);
   checks+=q**N;cases++;
  }
 }
}
if(checks!==3944600||cases!==97)throw Error([checks,cases]);
```

For the structural dictionary, the shared overlap is the glue: equal alignments make cycles of sites; reflected alignments identify sites in pairs. Counting them separately and subtracting the reflected-periodic seam is the same orbit correction one needs before collapsing labeled tournament tilings. The two numerical quotient sizes need not agree.
