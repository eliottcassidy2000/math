# Exact eighth-grid saturation for every four-sheet bank {2,3,5,r}

For every prime r≥7 the saturation cutoff is **r+25/2**: every eighth-grid price at or above this value occurs, while **r+99/8** does not. Normalize by the bank's H. This is a result for exactly four sheets; later sheets may fill gaps. For r=7 use the [exact four-smallest certificate](https://github.com/eliottcassidy2000/math/blob/17670f9a12f68bae0fa63ee0c9737ed99113c311/research/mixed_prime_2357_exact_eighth_saturation_39_over_2_20261214.md). Here is a uniform proof for r≥11.

## The missing eighth

Use the [balanced prefix norm and prime-free decomposition](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md), with K=r+99/8. An odd numerator over eight requires all four high directions in an odd prime-free block. The smallest nontrivial address is 7, so such a block cannot occur away from address 1. A second nonzero block costs at least 7, and the [known first-eighth lower bound](https://github.com/eliottcassidy2000/math/blob/50ef93046b1b260f471f4deeac67c05ce1ecfc2d/research/mixed_prime_first_eighth_banks_minimum_two_three_five_20261214.md) is r+77/8. The extra 7 is larger than the available headroom.

Let the r-slices be X,−X−D,D (r²>K). The r-axis alone charges L(X)+L(D), with L=absolute mass/8. Any high p level in D would force L(D)≥pr by divisibility and cancellation across p. In particular D cannot be high in 5, so X is high in 5 and L(X)≥5. Since 2r+5>K for r≥11, D is binary in all old directions. Also 2r is unaffordable as its amplitude; orient D=rB. We are left with L(X)≤99/8, identical to the previous three-axis companion box. The 2,352 candidates are classified by the replay below. At r≥13 all corrections in the middle slice at a binary site are r plus a fixed term: the old-axis prefix containing ±r has a perturbation bounded by L(X) via the complementary boxes, strictly less than r. Other sites have no r, and the final slice has standard cost. Thus check r=11 and 13 only. The offset 198 in sixteenths, corresponding to 99/8, is absent in both. The lower replay uses the [exact prior prefix-box reduction](https://github.com/eliottcassidy2000/math/blob/17670f9a12f68bae0fa63ee0c9737ed99113c311/research/mixed_prime_2357_exact_eighth_saturation_39_over_2_20261214.md) and prunes the total mass in finalized cells.

## Two interleaved runways and one reserved address

Address 7 permits advancing by 56 eighth-numerator units, independent of address 1. For the odd targets, start at 8r+101 and realize 28 consecutive odd eighth-numerators through 8r+155. Use the [signed price formula](https://github.com/eliottcassidy2000/math/blob/9c066f780d7e94440cd3de96360dd44e5159b69a/research/mixed_prime_signed_singleton_stars_exact_denominator_obstruction_20261214.md) on singleton stars with shift weights m_p p, |m_p|≤3 on the small sheets and +r on the fourth, and |c|≤25. Include the same mixed-shift bridge as at r=7, with +r in place of +7. It contributes offset 115 where this singleton bank has a hole. For r≥61 all prices minus r are constant in normalized units: only one cube carries r; at each site of that cube, exactly one prefix in each direction has an r contribution. The other cubes have total absolute amplitudes at most 25+6+9+15=55 (also true for the bridge). This fixes the signs of those prefixes and makes the norm affine. There are sixteen r-carrying sites, leading to slope one after normalization. Thus a direct check at all odd integers 11 through 61 certifies every larger prime as well.

For even numerators, use only the three small sheets, with binary extension in r. The signed-star replay with no r-shift realizes the 28 consecutive even numerators from 188 through 242. The same address 7 works to add multiples of 56, so every even numerator from 188 occurs. Since 8r+100≥188 for r≥11, this supplies the even half of the required runway. Together the upper and lower certificates prove the exact cutoff.

### Upper replay
```js
const worksheet=(r,skipFourth=false)=>{
 const P=[2,3,5,r], witnesses=new Set();
 for(let i=-3;i<=3;i++)for(let j=-3;j<=3;j++)for(let k=-3;k<=3;k++)for(let c=-25;c<=25;c++){
   const W=[2*i,3*j,5*k,skipFourth?0:r];
   let raw=8*W.reduce((v,w)=>v+Math.abs(w),0);
   for(let z=0;z<16;z++){
     let u=0,a=0,b=0;
     for(let d=0;d<4;d++)if(z>>d&1){const w=W[d];u+=w;a=Math.max(a,w);b=Math.max(b,-w);}
     raw+=Math.max(c+u+2*b,-c-u+2*a);
   }
   witnesses.add(raw/2);
 }
 return witnesses;
};
function bridge(r){
 const A=new Map;
 for(const [mask,w] of [[0,-1],[1,-4],[3,-6],[4,5],[8,r]])for(let z=0;z<16;z++){
   const y=Array.from({length:4},(_,j)=>z>>j&1), x=y.map((a,j)=>a+(mask>>j&1));
   const row=A.get(x.join())||new Int32Array(8),sgn=y.reduce((m,b)=>m+b,0)%2?-1:1;
   for(let j=0;j<4;j++)row[2*j+y[j]]+=sgn*w;
   A.set(x.join(),row);
 }
 let raw=0;for(const row of A.values())raw+=Math.max(...[0,2,4,6].map(i=>Math.abs(row[i])+Math.abs(row[i+1])));
 return raw/2;
}
for(let r=11;r<=61;r+=2){
 const W=worksheet(r);
 W.add(bridge(r));
 for(let j=101;j<=155;j+=2)if(!W.has(8*r+j))throw Error(JSON.stringify([r,j]));
}
const even=worksheet(11,true);
for(let j=188;j<=242;j+=2)if(!even.has(j))throw Error(j);

```

### Lower replay
```js

const P=[2,3,5], sz=[5,4,3], str=[1,5,20], N=60, cap=99;
const coord=Array.from({length:N},(_,i)=>str.map((u,j)=>Math.floor(i/u)%sz[j]));
const terms=[];
for(let i=0;i<N;i++){
  const e=coord[i], w=e.reduce((m,v,j)=>m*P[j]**v,1);
  if(e.some((v,j)=>v===sz[j]-1)||8*w>cap)continue;
  const sites=[];
  for(let mask=0;mask<8;mask++){
    let k=i,s=w;
    for(let j=0;j<3;j++)if(mask>>j&1){k+=str[j];s=-s;}
    sites.push([k,s]);
  }
  terms.push({w,sites,h:e.reduce((m,k,j)=>m|(k>0?1<<j:0),0)});
}
terms.sort((a,b)=>b.w-a.w);
const X=new Int32Array(N), Rs=[11,13], hist=Rs.map(()=>({}));
const B=Rs.map(r=>coord.map(c=>c.every(v=>v<2)?r*(-1)**(c[0]+c[1]+c[2]):0));
let boxes=0, high=0;
function norm(j){
  const Y=B[j], r=Rs[j], A=[X,Y.map((y,i)=>-X[i]-y),Y];
  let s=0;
  for(let i=0;i<N;i++)for(let l=0;l<3;l++){
    const v=A[l][i]; let a=0;
    for(let k=0;k<l;k++)a+=A[k][i];
    let m=Math.abs(a)+Math.abs(a+v);
    for(let k=0;k<3;k++){
      let b=0;
      for(let h=1;h<=coord[i][k];h++)b+=A[l][i-h*str[k]];
      m=Math.max(m,Math.abs(b)+Math.abs(b+v));
    }
    s+=m;
    if(s>16*r+198)return;
  }
  const offset=s-16*r;
  if(offset%4===2)hist[j][offset]=(hist[j][offset]||0)+1;
}

const suffix=[...new Array(terms.length).fill(0),0],last=new Int32Array(N),final=terms.map(()=>[]);
last.fill(-1);
for(let i=terms.length-1;i>=0;i--)suffix[i]=suffix[i+1]|terms[i].h;
terms.forEach((v,i)=>v.sites.forEach(([j])=>{last[j]=i;}));
for(let j=0;j<N;j++)if(last[j]>=0)final[last[j]].push(j);
function dfs(i,active,paid){
 if((active|suffix[i])!==7)return;
 if(i===terms.length){
    boxes++;high++;Rs.forEach((_,j)=>norm(j));return;
 }
 const {w,sites,h}=terms[i],lim=Math.floor(cap/(8*w));
 for(const [j,v] of sites)X[j]-=lim*v;
 for(let c=-lim;c<=lim;c++){
   let l=paid;
   for(const j of final[i])l+=Math.abs(X[j]);
   if(l<=cap)dfs(i+1,c?active|h:active,l);
   for(const [j,v] of sites)X[j]+=v;
 }
 for(const [j,v] of sites)X[j]-=(lim+1)*v;
}
dfs(0,0,0);

if(high!==2352||hist.some(x=>JSON.stringify(x)!=='{"154":1,"166":4,"174":4,"178":1,"186":4,"190":2,"194":3}'))throw Error(JSON.stringify({high,hist}));
```
