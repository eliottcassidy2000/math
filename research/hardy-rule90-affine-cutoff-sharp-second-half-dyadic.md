# Rule 90 affine cutoff: a sharp second-half jump and its boundary deficit

Use the [cumulative singleton word count and its clipped-core boundary correction](https://github.com/eliottcassidy2000/math/blob/4fbd1d8da276e2caaa1adf8e03f9790bde972697/research/hardy-rule90-wide-finite-time-affine-intercept.md). For T>=2 write P for the largest power of two at most T.

* If **P <= T < 3P/2**, the wide affine formula already holds for every width **k>=2T**. No earlier-onset claim is needed here.
* If **3P/2 <= T < 2P**, the exact affine onset is **k=4P**. At width 4P−1 the deficit is the number of powers of two r in [2P−T, P/2]; at width 4P−2 it is twice that number.

Thus the late half-block has a sharp jump governed by joint left/right clipping, not by the occupied width of any individual row.

## Two-direction clipping lemma

Work in half-lattice coordinates, so occupied positions are submasks of the time. A nonfull normalized core that can occur as both a prefix and a suffix corresponds to a prefix and to its reversal as a prefix. Let its largest occupied index be h=Q+j, with Q dyadic and 0<=j<Q. (A single occupied site is already a full-row core.) Each prefix depends only on the time modulo 2Q. Its first block is the full set A of submasks of some v<Q, and its second block is Q plus those same submasks at most j. The largest occupied index of the second block gives j as a submask of v, and v is uniquely determined by the first block. We have j<v, since j=v would make the core a full row at time Q+v.

Let r be the gap from j to its next submask u=j+r of v. The first excluded one in this prefix is therefore at h+r. The analogous reverse prefix has low-time parameter w and following gap l. Reversing the original prefix, its highest occupied index below Q comes from reflecting u: it is Q+j−u=Q−r. Indeed any reflected second-block index lies at most j, and Q+j−u>j. Hence w=Q−r, and by symmetry v=Q−l. This yields

    h+l+r = 2Q+j+r−v <= 2Q,

since j+r is a submask of v. In ordinary lattice coordinates the two placement intervals collide until width 2(h+l+r). This threshold is always even. A core available in only one orientation cannot cause a deficit at widths >=2T.

If Q=P and T<3P/2, both v,w<=T−P<P/2, but r<=v and w=P−r>P/2: a contradiction. For smaller Q the threshold is at most 4Q<=2P. This proves the early half-block claim, and also bounds every threshold by 4P in the late half.

## Equality, and the size of the last gap

Equality h+l+r=2Q forces j+r=v and, symmetrically, j+l=w. Thus j is the penultimate submask of both v and w, so r=lowbit(v), l=lowbit(w). Since v=Q−l and w=Q−r, with l,r both powers of two less than Q, this implies r=l. The only equality cores are therefore the progressions 0,r,2r,...,2Q−2r. Indeed v=w=Q−r has exactly those low a bits zero when r=2^a, and its submasks are all multiples of r through Q−r. The two halves of the core join into the displayed progression, with first occurrence as a clipped prefix at time 2Q−r. Conversely this realizes each equality case. For Q=P the eligible powers of two are exactly those stated above, including r=P/2 as soon as T reaches 3P/2. At k=4P−1 or 4P−2 all other collision thresholds contribute zero, and each equality core contributes respectively one or two. Both widths are within the boundary correction's range k>=2T.

## 119 finite checks of the cutoff and last-width multiplicity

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


for(let T=2;T<=120;T++){
 const z=boundary(T),P=2**Math.floor(Math.log2(T)),late=2*T>=3*P,expected=[];
 for(let r=P/2;r>=2*P-T;r/=2)expected.push(2*r);
 const actual=z.profiles.filter(x=>!x.full&&x.L>=0&&x.R>=0&&x.w+x.L+x.R+1===4*P);
 if(z.max>(late?4*P:2*T)||actual.length!==expected.length)throw Error("cutoff "+T);
 const got=actual.map(x=>x.L+1).sort((a,b)=>a-b);
 if(got.some((v,i)=>v!==expected[expected.length-i-1]))throw Error("gap "+T);
}
~~~

This is a finite-pattern theorem for public Rule 90, not a result on Rule 30 or the prime-input Gilbreath conjecture.
