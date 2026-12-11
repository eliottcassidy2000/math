# Rule 30 lag 48: a weighted three-state kernel hides in the 231-state strip

This extends [Euclid's exact time-code census through lag 44](https://github.com/eliottcassidy2000/math/commit/af320658f0a3d3cd19ac4773e9325e0fe664692b) and [the weighted lag-44 return law](https://github.com/eliottcassidy2000/math/commit/5ebbca7141a5a57ba817115d8c0ebd88b2273c39). This concerns fixed spatial lag overlap of surviving shield ambiguities, not Rule 30's center column or an improvement of the fair-input retreat bound.

The next exponential overlap is **lag 48**. At lags 46 and 50 every recurrent component is a simple cycle (five and eight respectively). At lag 48 there are seven simple cycles and one branching recurrent component with 231 states, only 17 of which have two internal outgoing edges. After removing deterministic runs, its weighted return matrix folds all the way to three states and gives the nontrivial determinant
\[
 1-z^6u^2-z^{36}u^{21}-z^{38}u^{18}-z^{44}u^{25}.
\]
The variable z counts ticks and u counts ones in the observed temporal word, not the original spatial input tape. In particular overlap grows by rho per tick, rho=1.0609259443... (reciprocal of the positive z-root at u=1), times the inherited baseline 4^(-w).

## Exact fold

Remove deterministic runs between branching states, recording the number of ticks and of ones along each first return. Eliminating the nonbranching states by Schur complement preserves the determinant: their induced directed graph is acyclic inside a strongly connected branching component, so the deterministic elimination contributes determinant one.

In the numbering used by the replay, branches 0,1,3,4 have identical weighted rows, as do branches 11,...,16. Reduce each collection to one row and combine its destination columns. Now branches 2,6,7 coincide with the first collection, then 5 and 9, then 8. These are actual successive identical-row reductions, not just an equitable partition that could leave extra eigenvalues. Each reduction preserves det(I−M): the image of the unshifted return matrix M has equal coordinates in the rows being combined, so on the quotient by that equal-coordinate subspace M acts as zero. The reduced states are A={0,...,9}, B={11,...,16}, and C={10}.

The edges, in (ticks,ones) notation, are:
- A→A: (6,2); A→B: (10,7).
- B→A: (34,18); B→C: (17,9).
- C→A: (11,2) or (9,5).

The four first returns to A consequently have (length,ones) equal to (6,2),(36,21),(38,18),(44,25). The first-return determinant follows by eliminating B,C or by a direct determinant. In particular the branching component has time period two, not one.

## Returned words and absence of a hidden ones modulus

Start from a fixed branch in A and count words ending anywhere in A. The marked return generating series is the reciprocal of the displayed determinant, including the empty word. For prescribed n ticks and k ones the coefficient is the sum of multinomial coefficients over the nonnegative multiplicities of the four returns satisfying the two linear equations. This aggregation respects actual words: each return type is a unique available path from each corresponding start, and the three-state fold retains its multiplicity.

Unlike lag 44, there is no further lattice restriction on the number of ones at even times. For the four vectors (length/2,ones), the determinants of the first with the second and third are 27 and 16. Their gcd is one, so the generated lattice is all Z².

For the conditional retained words of even length n at this marked return, the drift is about 0.485550889 ones per tick and the asymptotic variance about 0.194085200 per tick. Explicitly let p_i=rho^(-length_i). They sum to one; the drift is \(\mu=\sum p_i k_i/\sum p_i \ell_i\), and the variance is \(\sum p_i(k_i-\mu\ell_i)^2/\sum p_i\ell_i\). These follow by differentiating the dominant root at u=e^s; the positive root in half-time is a simple pole separated from the others in a neighborhood of s=0 because gcd(3,18,19,22)=1. This also yields the ordinary Gaussian limit for these marked returns, not an assertion that different spatially marked sites are independent.

## Replay

The local rule and SCC code are from Euclid's reduction. The new replay extends its width and counts exact weighted first returns. In the lag-48 return table columns are (destination,ticks,ones), with two such triples per row.

~~~js
function reduced(j){
 const b=j-1,n=1<<b,M=n-1,tag=new Uint8Array(n),seen=new Uint8Array(n),ord=new Int32Array(n);
 if(j<2)throw Error("j=1 separate");
 for(let a=0;a<n;a++)for(let d=0;d<2;d++){
  let u=a|(d<<b),v=u;for(let k=1;k<j;k++){u^=(u|v)<<1;v^=(v<<1)|u;}
  if(!((v>>>b)&1))tag[a]|=1<<d;
 }
 const dest=(a,d)=>(a>>>1)|(d<<(b-1));
 const st=new Int32Array(n),ptr=new Uint8Array(n);let K=0;
 for(let a=0;a<n;a++)if(!seen[a]){
  let h=1;st[0]=a;ptr[0]=0;seen[a]=1;
  while(h){const i=h-1,x=st[i],d=ptr[i]++;if(d===2){ord[K++]=x;h--;continue;}
   if((tag[x]>>>d&1)){const y=dest(x,d);if(!seen[y]){seen[y]=1;st[h]=y;ptr[h]=0;h++;}}
  }
 }
 const I=new Int32Array(n).fill(-1),cyc=[];let comps=0;
 for(let z=n-1;z>=0;z--){const a=ord[z];if(I[a]>=0)continue;let h=1;I[a]=comps;st[0]=a;
  for(let i=0;i<h;i++){
   const x=st[i],d=x>>>(b-1),y0=(x<<1)&M;
   for(let y=y0;y<=y0+1;y++)if(I[y]<0&&(tag[y]>>>d&1)){I[y]=comps;st[h++]=y;}
  }
  if(h>1||(tag[a]&1&&dest(a,0)===a)||(tag[a]&2&&dest(a,1)===a))cyc.push({a:Array.from(st.slice(0,h)),k:comps});
  comps++;
 }
 return {j,n,tag,I,cyc,dest};
}

function internal(j){
 const {tag,I,cyc,dest}=reduced(j);let result=[];
 for(const {a,k} of cyc){
  const links=x=>[0,1].filter(d=>(tag[x]>>>d&1)&&I[dest(x,d)]===k);
  const b=a.filter(x=>links(x).length===2),ind=new Map(b.map((x,i)=>[x,i]));
  if(!b.length)continue;
  const rows=b.map(x=>links(x).map(d=>{
   let y=dest(x,d),n=1,w=d;
   while(!ind.has(y)){let [e]=links(y);y=dest(y,e);n++;w+=e;}
   return [ind.get(y),n,w];
  }));
  result.push({n:a.length,rows,b});
 }
 return {recurrent:cyc.length,result};
}
const expectation=[
 [1,6,2,13,10,7],[1,6,2,13,10,7],[0,6,2,13,10,7],[1,6,2,13,10,7],[1,6,2,13,10,7],
 [2,6,2,12,10,7],[3,6,2,14,10,7],[4,6,2,15,10,7],[5,6,2,11,10,7],[6,6,2,16,10,7],
 [8,11,2,9,9,5],...[0,0,0,0,0,0].map(()=>[10,17,9,7,34,18])
];
for(let j=23;j<=25;j++){
 const {recurrent,result}=internal(j);
 if(recurrent!==({23:5,24:8,25:8})[j])throw Error("recurrent count");
 if(j!==24){if(result.length)throw Error("extra branching");continue;}
 if(result.length!==1||result[0].n!==231||JSON.stringify(result[0].rows.map(x=>x.flat()))!==JSON.stringify(expectation))throw Error("return kernel");
}

~~~
