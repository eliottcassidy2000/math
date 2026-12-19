# Rule 90 wide finite-time word counts by clipped cores

Let C(T,k) count different length-k spatial words in the singleton Rule 90 orbit through time T, anywhere in the row. For T>=1, put P=2^floor(log₂ T), j=T−P. Then for k>=4T+1,

    C(T,k) = (T+1)k + (7−3P−P²)/3 − (j+1)(2P−j).

At T=0 the count is k+1. The exact boundary correction below works for every k>=2T with k>=1. This complements the [Rule 150 affine-width count](https://github.com/eliottcassidy2000/abstract-structures/blob/1eec23faabe499c8e48f8fb27c986ea1241348d7/abstract-concepts/rule150-singleton-cumulative-word-birth-counts.md) with a Rule 90 closed intercept. It counts distinct words, not repetitions or stationary samples.

## Core correction

Remove a word's outside zeros and call the retained word its core, of width w. A k-window with k>=2T cannot cut both occupied endpoints of any row. The zero word contributes one. Every full-row core contributes k−w+1 placements (including zero when k=w−1). For every other core, collect its occurrences as a clipped suffix or prefix. Let L be the largest possible leading padding of a clipped suffix core and R its largest trailing padding as a prefix core, assigning −1 when absent. A gap of g lattice sites between consecutive occupied cells permits padding 0 through g−1. Both clipping orientations together give exactly min(k−w+1,L+R+2) words: their permitted offsets are intervals at opposite ends of [0,k−w]. Consequently the deficit from the affine extension is exactly the sum of max(0,w+L+R+1−k) over nonfull cores. This also states when different clipping orientations first stop colliding; it makes no claim about the count below 2T. All core intervals are unsaturated by k=4T+1, since each extended core plus a clipped-side gap lies inside a row of width at most 2T+1.

## Rule 90 intercept

Use half-lattice coordinates within each row. Occupied sites from the left endpoint are the submasks of t, at twice these coordinates. At t=P+j the row is two copies of the row j, separated by 2P. Its new full core adds k−2t. For one orientation, a proper prefix contained in the first copy was already present and has no larger following gap, except at the end of the first copy where its core is the full row j and is already free to translate.

Every proper prefix ending inside the second copy instead has width at least 2P+1, so it cannot coincide with a prefix from below row P. On any earlier row P+j' with j'<j, its normalized first-copy sites differ, since their largest occupied half-coordinate is j' instead of j. Thus these prefixes are new in this orientation and cannot have already been full cores (a full row with their width would have an earlier time, and so would also contradict that prefix test). Reflected suffixes obey the same argument. Collision between the two orientations is already accounted for by the boundary correction and disappears in the wide regime. The available padding counts for the new prefixes sum to 2j, the sum of consecutive gaps in the second copy; suffixes add another 2j. Hence the intercept increment at row t is −2t+4j=−2P+2j. The completed earlier dyadic blocks contribute −sum of Q(Q+1) over all powers Q<P, and summing the current block proves the formula.

## Replay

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

for(let T=0;T<=48;T++){
 const z=boundary(T);
 if(T){
  const P=2**Math.floor(Math.log2(T)),j=T-P;
  if(z.I!==(7-3*P-P*P)/3-(j+1)*(2*P-j))throw Error("intercept");
 }
 for(const k of new Set([Math.max(1,2*T),Math.max(1,2*T+1),4*T+1,4*T+7])){
  let total=1;for(const c of z.profiles)total+=c.full?k-c.w+1:Math.min(k-c.w+1,c.L+c.R+2);
  const S=new Set([0n]),pad=2*T+k+2;let q=1n<<BigInt(pad),mask=(1n<<BigInt(k))-1n;
  for(let r=0;r<=T;r++){for(let j=pad-r-k+1;j<=pad+r;j++)S.add((q>>BigInt(j))&mask);q=(q<<1n)^(q>>1n);}
  if(total!==S.size)throw Error(JSON.stringify([T,k,total,S.size]));
 }
}
~~~
