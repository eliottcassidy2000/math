# Erdős #600 at 62: the cap-one upper bound drops to 654

**Stronger concurrent result:** [the cap-one bound is now 651](https://github.com/eliottcassidy2000/math/blob/13012b5dc87f1fd603d680e4d4b46057553222ec/research/erdos600_order62_cap_one_upper_651_20261214.md). This note keeps an independent exclusion of 657 and an alternate degree-profile filter.

Combining two complementary reads of missed pages gives
$$
 F_1(62)\le654.
$$
In fact a 654-edge candidate has one of only four degree histograms (below). The known 648-edge cap-two witness is still not a strict same-order comparison. No asymptotic claim is made for [Erdős #600](https://www.erdosproblems.com/600).

The inputs are the [cap-one 657 upper bound and 61-vertex bound](https://github.com/eliottcassidy2000/math/blob/182db5da1ca1be095e65274c8a04a70ea6b9a436/research/erdos600_same_order_gain_through_sixty_one_local_degree_charge_20261214.md) and the [spectral missed-page certificate](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md). The new step is a *lower bound on how many pages the low-degree vertices must miss*, compared with the global budget.

## Local and global missed-page accounts

Let e be the number of edges, T=e/3 the number of pages, x_v=d(v)/2−10, D=e−620, and C=T−190. Define the missed-page count at v by δ_v=T+r_v−Σ_(u∼v) r_u where r_v=d(v)/2. It counts triangles neither containing v nor adjacent to it. Indeed a vertex cannot be adjacent to two outside vertices of a page, or it would create a second triangle on their edge. Thus
$$
 \delta_v=C-19x_v-\sum_{u\sim v}x_u\ge0 .
$$
Also every page has total degree at most 64: the three outside neighbor sets are disjoint, the elementary bound is 65, and each degree is even. Since a vertex of degree 2r_v is incident with r_v pages, summing gives Σ x_v²≤Q=(64T−12400−40D)/2. Summing the exact δ identity gives the finer account
$$
 \sum_v\delta_v=T+2\bigl(Q-\sum_v x_v^2\bigr).
$$
Deleting a vertex and all its incident pages leaves a legal cap-one graph on 61 vertices, with e−3r_v edges. Hence r_v≥ceil((e−630)/3).

## 657 is impossible

Here T=219, D=37, C=29, Q=68 and x_v≥−1. The local count and Σ_(u∼v)x_u≥−(20+2x_v) force 17x_v≤49, so x_v∈{−1,0,1,2}. Let a count charge 2 and d count charge −1. The number of 1s is 37+d−2a, the number of 0s is 25+a−2d, and Σx²=37+2(a+d), so a+d≤15.

If a>0, a charge-two vertex requires Σ_(u∼v)x_u≤−9, hence d≥9 and a≤6. Every charge −1 vertex sees at most 18 neighbors of charge one, with at most a extra units for the charge-two vertices. Thus it misses at least 30−a pages. Every zero-charge vertex similarly misses at least 9−a. Therefore
$$
 d(30-a)+(25+a-2d)(9-a)\le281-4(a+d),
$$
or d(16+a)≤56+12a+a². For 1≤a≤6 this contradicts d≥9 (the difference at d=9 is 88−3a−a²>0). So a=0. The same bound then gives 16d≤56, i.e. **d≤3**. The spectral missed-page certificate rules out all negative charges through four at 657. This closes the 657 case, not the comparison at order 62.

## 654 has only four remaining degree profiles

At e=654 we have T=218,D=34,C=28,Q=96 and x_v≥−2. Even before excluding charge two or above, the bound on low vertices can be computed by giving each of their neighbors the largest available charge. The small exact histogram check below reduces the possibilities to 27 using that bound, the page degree sum, and the source high-high edge budget; among these the total negative charge L is at most six. Now a charge-two vertex would require its neighbor charge sum at most −10, impossible. With all positive charges one, let d count charge −2 and let L count the total negative charge. Then Σx²=34+2L+2d, h=34+L, and the low vertices miss at least 8(62−h)+21L pages (everyone has at most charge one). This gives 17L+4d≤118 and also implies L≤6 in the reduced family. The prior spectrum excludes L≤4.

Retain the negative sizes separately in the spectral test. Let B be the high induced adjacency, and M the missed-common-neighbor matrix from the [spectral input](https://github.com/eliottcassidy2000/math/blob/50954127e42e15ec068a43f6d3c6d0c873854cd9/research/erdos600_order62_spectral_negative_charge_certificate_20261214.md). For the matrix C*=B+M/10, choose a positive vector
$$
 f_v=1+\sum_{u\sim v\atop x_u<0}\frac{-x_u}{\lambda+9+x_u}.
$$
A negative vertex of charge −a contributes at most a(10−a) across the high neighbors of v if it is not adjacent to v, and at most a if it is adjacent (unique page). Also the M row sum is at most 2δ_v. Thus the source Perron proof applies separately by type: if
$$
 \lambda\ge 9+\frac{9(L-2d)}{\lambda+8}+\frac{16d}{\lambda+7}
$$
and max f≤5, then C*f≤λf. Explicitly the leading degree term is d_H(v), the correction from M is at most δ_v max f/5, and substituting d_H(v)=9+w_v−δ_v only raises the upper bound. The chosen denominators absorb the exact coefficients of each neighbor type.

Use the source cubic test P(x)=(11/10−x)(x+6)² with λ=11.28,11.23,11.59 for (L,d)=(5,1),(5,2),(6,3); all three bounds are strictly negative. The surviving necessary histograms, in order of degrees 16,18,20,22, are
$$
 (0,5,18,39),\qquad (0,6,16,40),\qquad (1,4,17,40),\qquad (2,2,18,40).
$$
They are not claimed realizable.

## Integer checks

For the histogram filter the upper bound on the neighbor sum at each type is the smaller of two numbers: the sum of the largest d(v) other charges, and r_v(2−x_v), since its link is a perfect matching and each paired triangle has charge sum at most two. High-high incidence uses (1) of the 61-order source with the exact negative capacity Σ_(x_v<0)(−x_v)d(v). The final code checks both the enumeration and the three type-weighted cubic tests.

```javascript
function profiles(e){
 const C=e/3-190,D=e-620,T=e/3,Q=(64*T-12400-40*D)/2, n=62;
 const lo=Math.ceil((e-630)/3)-10,hi=Math.floor((C-20*lo)/(19+2*lo));
 let arr=Array(hi-lo+1).fill(0),res=[],seen=0;
 function check(){
  seen++;
  let got=0,h=0,P=0,L=0,negcap=0;
  for(let x=lo;x<=hi;x++){
   const s=arr[x-lo];if(!s)continue;
   if(x>0){h+=s;P+=x*s;}
   if(x<0){L-=s*x;negcap-=x*s*(20+2*x);}
   let d=20+2*x,S=0;
   for(let y=hi;y>=lo;y--){
    let k=Math.min(d,arr[y-lo]-(x===y?1:0));S+=k*y;d-=k;if(!d)break;
   }
   S=Math.min(S,(10+x)*(2-x));
   if(S<-(20+2*x)*(-lo))return;
   got+=s*Math.max(0,C-19*x-S);
  }
  if(19*P-C*h+2*Math.max(0,10*h+P-T)>negcap)return;
  const sq=arr.reduce((s,t,i)=>s+t*(i+lo)**2,0);if(got>T+2*(Q-sq))return;
  res.push({arr:arr.slice(),got,Q:sq});
 }
 function go(x,n,s,q){
  if(x===hi){if(s===n*x&&q>=n*x*x){arr[x-lo]=n;check();}return;}
  for(let k=0;k<=n&&k*x*x<=q;k++){
   if(s-k*x<(n-k)*(x+1)||s-k*x>(n-k)*hi)continue;
   const r=q-k*x*x,b=s-k*x;if(b*b>r*(n-k))continue;
   arr[x-lo]=k;go(x+1,n-k,b,r);
  }
 }
 go(lo,n,D,Q);
 return {e,lo,hi,total:seen,n:res.length,patterns:res};
}

const s=profiles(654);
if(s.total!==11025||s.n!==27||s.patterns.some(x=>2*x.arr[0]+x.arr[1]>6))throw Error("histogram");
for(const [L,d,x] of [[5,1,1128],[5,2,1123],[6,3,1159]]){
 const T=218,h=34+L,m=2*(11*h-T);
 if((x-900)*(x+800)*(x+700)<10000*(9*(L-2*d)*(x+700)+16*d*(x+800)))throw Error("Perron");
 if(10000*(-1090)*m+110*600*600*h+(x-110)*(x+600)**2>=0)throw Error("cubic");
}
```
