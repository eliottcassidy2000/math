# The exact wall-profile dictionary is the Pascal row language

[Gauss's arbitrary-window profile construction](https://github.com/eliottcassidy2000/math/blob/0767c4bbfaff43db07215514395607a6fcae5d2b/research/gilbreath_arbitrary_window_lucas_profile_dictionary_20261214.md) groups signs with identical Boolean columns once the lower chart has been supplied. The exact universal dictionary at **any** width L, including zero, has size L²−L+2. Moreover, for width M=2^b≥4 the first possible common ceiling at which all profiles can occur on physical gates is **3M−3**, rather than the sufficient ceiling 4M−1. This is about possible transport columns before the chart-based activation test. It does not say a given lower chart activates all columns.

The counting polynomial itself is classical: [Allouche, Cellular automata and music, §2](https://algo.inria.fr/seminars/sem94-95/allouche.pdf#page=3) gives the binary Pascal horizontal factor complexity. The transfer to the clipped wall dictionary and the sharp dyadic ceiling are proved below. In particular the width-16 observation of 241 nonzero profiles uses the whole possible dictionary, and its first possible physical ceiling is depth 45. This differs from the [number of lower-chart parent cells](https://github.com/eliottcassidy2000/math/blob/983541739f39ff26b0bb76b9e87ff909913573e4/research/hardy_gilbreath_arbitrary_width_dyadic_window_exact_sensor_chart_20261214.md).

## Identification including the clipped profiles

Write ascending coordinates for the window, reversing the reported column if necessary. The profile of gate (a,i) at a window ending at T is the length-L factor of

    w_i(u) = 1 when u>=0 and u&i=i, and 0 otherwise

with last coordinate n=T−a. Allowing T to vary lets n be any nonnegative integer. Allowing the zero profile takes care of factors with n<i or entirely outside support. The finite word in a block of size M=2^b≥L has low-bit pattern f_j, with j=i mod M: f_j(u)=1 iff u&j=0 after complementing the mask for a horizontal Pascal row. More explicitly, in the vertical profile low condition u&i=i means the low word is supported on supersets of j, which is the reversal of f_j on the M positions. The high binary bits decide whether each of the at most two crossed blocks is on. Hence, up to reversing the window, the four types are zero, a full cyclic part, and either one-sided clip. The language of horizontal factors of zero-extended rows (1+X)^h in F₂ has the same four types: low parts are f_j with h mod M=M−1−j, and high bits decide which blocks are on.

The converse needs the boundary flags, not just the low rule. In horizontal rows, take the starting block index to be zero for the cyclic or left-only case, and index one with high row mask two for the right-only case. Choices of the high row mask give the required on/off pair, independently of the low word. In vertical columns with low-required mask j, the low word is the reversed f_j; reflection of the window interchanges the one-sided clips. Choose high gate mask zero for full cyclic, or high gate mask one for a window crossing blocks 0→1 or 1→2, which produce opposite one-sided clips. These patterns occur by T=4M−1 using the block representatives, or by the sharper ceiling below at dyadic width. Thus the exact vertical dictionary is the horizontal row language, not merely a similarly sized family.

## A self-contained count

Over F₂, row 2h is row h with a zero after every symbol; row 2h+1 doubles every symbol. There are two phases in each case. Let D(L) count all length-L factors of all rows, extended by zero on both ends.

* Length 2m: the two sparse phases have D(m) words each and meet only in zero. The aligned doubling phase contributes D(m) words, of which only zero was counted. The staggered doubling phase has D(m+1) words. Exactly four were counted: zero, each singleton at an end, and the all-one word. To see this, its internal pairs must agree, so coincidence with a sparse word forces all internal pairs zero and at most one nonzero end. Coincidence with the aligned doubling phase forces the entire word constant.
* Length 2m+1: the sparse phases have D(m+1) and D(m) words and meet only in zero. Each doubling phase contributes D(m+1) words, with two overlaps with the sparse union (zero and its free-end singleton). The two doubling phases meet in both constant words. Thus all-one is the only additional overlap to subtract.

The recurrences are D(2m)=3D(m)+D(m+1)−6 and D(2m+1)=D(m)+3D(m+1)−6. The bases D(1)=2, D(2)=4 are immediate. The stated polynomial satisfies both recurrences.

## The first universal dyadic ceiling

Let M≥4 be a power of two. Work in ascending order, with last coordinate n. A candidate gate at T has n≤T−1, so the proposed maximum last coordinate is 3M−4.

Every length-M cyclic word can be seen with i<M and M−1≤n≤2M−2, one representative for each phase. The case crossing from a forbidden to an allowed block occurs with i=M+j and M≤n≤2M−1. The opposite clip occurs with the same i and 2M≤n≤3M−1. Of the latter three last coordinates beyond 3M−4, all profiles are supported in the first two positions (or are zero), since the lower endpoint is past 2M−3. Every singleton in a window is realized by i=M−1 in the cyclic family. The two adjacent first positions, both one, are realized by i=M−2 because its two marked positions per period are consecutive. This proves sufficiency.

For necessity take the ascending word 111 followed by M−3 zeros. It occurs at n=3M−4 with i=M, on the last three positions of its on block. Suppose n<3M−4 and set u=n−M+1, the first window coordinate. Since the first symbol is one, u≥0. If i<M, any complete period of length M has weight a power of two, not three. If i≥2M, then u<2M and the first symbol must vanish. Finally if M≤i<2M, u≥M is necessary. For n<2M the only possibility is the full on block, again with weight a power of two. Otherwise u≤2M−4 and coordinate 2M−1 is one, strictly after the first three positions. These contradictions prove necessity. The two smaller dyadic cases M=1,2 have first ceilings 1,3.

This establishes that the dictionary is exhausted at a finite sharp horizon, but actual prime height still requires activation and cancellation from the situated lower chart. Even a complete chart can preserve the wrong height if the final link is not the immediate next prime, as the [fixed-prefix prime countermodel](https://github.com/eliottcassidy2000/math/blob/30fb5c39bf988bdeb95730646f01a71952b089c9/research/gilbreath_exact_prefix_unbounded_prime_endpoint_same_lower_chart_20261214.md) demonstrates.

## Replay

~~~js

function replay(){
 let c=0;for(let L=1;L<=65;L++){
  let M=1;while(M<L)M*=2;const D=new Set();
  const cap=(1n<<BigInt(L))-1n;
  for(let j=0;j<M;j++){
   let f=0n;for(let u=0;u<M;u++)if(!(u&j))f|=1n<<BigInt(u);
   for(let r=0;r<M;r++){
    const a=f>>BigInt(r),b=f<<BigInt(M-r);
    for(const w of [0n,a,b,a|b])D.add(w&cap);
   }
  }
  if(D.size!==L*L-L+2)throw Error(L+" dictionary "+D.size);
  if(L<=33){
   const T=4*M-1,R=new Set([0n]);
   for(let a=1;a<=T;a++)for(let i=0;i<=T-a;i++){
     let w=0n;for(let d=0;d<L;d++){const n=T-a-d;if(n>=i&&(n&i)===i)w|=1n<<BigInt(d);}R.add(w);
   }
   if(R.size!==D.size||[...R].some(w=>!D.has(w)))throw Error(L+" physical "+R.size);
   c++;
  }
 }
 return c;
}


function limits(L){
 const want=L*L-L+2,D=new Set([0n]);
 for(let n=0;n<500;n++){
  let only=null;
  for(let i=0;i<=n;i++){
    let z=0n;for(let d=0;d<L;d++){const k=n-d;if(k>=i&&(k&i)===i)z|=1n<<BigInt(d);}
    if(!D.has(z)){only={n,i,v:z.toString(2).padStart(L,'0')};D.add(z);}
  }
  if(D.size===want)return {L,T:n+1,only};
 }
}

if(replay()!==33)throw Error("physical dictionary");
for(let M of [1,2,4,8,16,32,64]){
 const ans=limits(M),want=M<4?2*M-1:3*M-3;
 if(ans.T!==want)throw Error(JSON.stringify(ans));
}
~~~
