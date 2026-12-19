# Rule 90: exact affine deficit at every width from 2T upward

Let T>=2, P be its leading binary power, and k>=2T. The [wide formula and boundary correction](https://github.com/eliottcassidy2000/math/blob/4fbd1d8da276e2caaa1adf8e03f9790bde972697/research/hardy-rule90-wide-finite-time-affine-intercept.md) and the [sharp late-half cutoff](https://github.com/eliottcassidy2000/math/blob/0a1278c3b6eff163298748e0efa447bc7b92187b/research/hardy-rule90-affine-cutoff-sharp-second-half-dyadic.md) extend to an exact logarithmic evaluator for the entire boundary, not only its last two widths.

Put K=4P−k and B=2P−T. For each power of two p≤P/2, put A=p−max(B,p/2+1), interpreting the second argument of max as 1 if p=1. Omit groups with A<0. Then the affine deficit is

    sum over p, over 0<=a<=A, over 0<=J<=P/p−2 of (K − 2a − 2pJ)_+.

Because A<p, for each p all fully positive columns can be summed as one arithmetic progression, followed by at most one partially positive column. The displayed formula therefore takes O(log P) arithmetic operations, with exact integer output. This is complementary to the [ruler-based palindrome census](https://github.com/eliottcassidy2000/abstract-structures/blob/e5be6dd91532cc81ff0608bcd251eb804ebaf54e/abstract-concepts/rule90-two-sided-clipped-core-ruler-classification.md), with a direct path from the gaps to the deficit.

## Proof

Use the earlier two-direction clipping lemma, in half-lattice coordinates, writing h=Q+j for the core's largest site, v and w for the two low-time parameters, and r,l for the following gaps on its two orientations. It gave v=Q−l and w=Q−r. Any submask-row gap for v is at most Q−v: a jump at active bit b has length 2^b−(v mod 2^b), and this is <=Q−v since the contribution of all bits at or above b is at most Q−2^b. Hence r<=l, and reflection yields l<=r. Equality requires v>=Q/2, so 1<=r<=Q/2.

Let p be the least power of two ≥r. The submask pattern v=Q−r splits into Q/p repeated blocks with the identical short template given by the submasks of p−r. Every inter-block gap is r; every gap within a short block is strictly smaller, since its jump bit has size at most p/2<r for p>1. Thus the prefixes with following gap r have j=p−r+mp, for m=0,...,Q/p−2, and every such core is palindromic: it consists of full identical symmetric short blocks. It first clips in a row Q+v=2Q−r. Smaller scales Q<P have cutoff at most 4Q<=2T and contribute nothing in the stated width range.

For Q=P the visibility condition is r>=B. The cutoff at this core is 2(h+2r)=4P−2(p−r)−2pJ when J=P/p−2−m. Grouping r by p and setting a=p−r gives the claimed expression. Its function of width reduces at 4P−1 and 4P−2 to precisely the powers-of-two contribution already known.

## Replay against explicit core maps

~~~js


function boundary(T){
 const info=new Map();let row=1n,D=2*T+1;
 for(let t=0;t<=T;t++){
  const inds=[];for(let i=0;i<=2*t;i++)if(row>>BigInt(i)&1n)inds.push(i);
  const get=(x,w)=>{let z=info.get(x);if(!z){z={x,w,L:-1,R:-1,full:false};info.set(x,z);}return z;};
  get(row,2*t+1).full=true;
  for(let i=1;i<inds.length;i++){
    const x=row>>BigInt(inds[i]);get(x,2*t-inds[i]+1).L=Math.max(get(x,2*t-inds[i]+1).L,inds[i]-inds[i-1]-1);
    const j=inds.length-i-1,y=row&((1n<<BigInt(inds[j]+1))-1n);
    get(y,inds[j]+1).R=Math.max(get(y,inds[j]+1).R,inds[j+1]-inds[j]-1);
  }
  row=(row<<2n)^row;
 }
 let A=0,I=1,max=0,who=[];
 for(const z of info.values())if(z.full){A++;I+=1-z.w;}else{
 I+=z.L+z.R+2;
 const cut=z.w+z.L+z.R+1;if(cut>max){max=cut;who=[];}
 if(cut===max)who.push(z);
 }
 return {T,D,A,I,max,who:who.slice(0,5).map(z=>({...z,x:z.x.toString(2)})),num:info.size,profiles:[...info.values()]};
}



const pos=x=>Math.max(x,0);
function deficit(T,k){
 const P=2**Math.floor(Math.log2(T)),K=4*P-k,B=2*P-T;
 if(K<=0)return 0;
 let D=0;
 for(let p=1;p<=P/2;p*=2){
  const A=p-Math.max(B,p===1?1:p/2+1);
  if(A<0)continue;
  const last=P/p-2;
  const n=Math.min(last+1,Math.max(0,1+Math.floor((K-1-2*A)/(2*p))));
  D+=(A+1)*(n*(K-A)-p*n*(n-1));
  if(n<=last){
   const z=K-2*p*n,m=Math.min(A+1,Math.max(0,1+Math.floor((z-1)/2)));
   D+=m*z-m*(m-1);
  }
 }
 return D;
}

let checks=0;
for(let T=2;T<=125;T++){
 const z=boundary(T),P=2**Math.floor(Math.log2(T));
 for(let k=2*T;k<=4*P;k++){
  let expected=0;
  for(const x of z.profiles)if(!x.full)expected+=Math.max(0,x.w+x.L+x.R+1-k);
  if(deficit(T,k)!==expected)throw Error(JSON.stringify([T,k,deficit(T,k),expected]));
  checks++;
 }
}
if(checks!==5704)throw Error("check total");
~~~

This counts spatial words on a public additive automaton, not the Rule 30 center or integer differences of prime input.
