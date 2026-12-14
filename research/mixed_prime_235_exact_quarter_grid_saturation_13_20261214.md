# The quarter-grid saturation cutoff for {2,3,5} is exactly 13

**Exact.** In the mixed-prime padded cycle model, every normalized cost in (1/4)Z at or above 13 occurs for sheets 2,3,5. The immediately preceding cost 51/4 does not occur. All positive witnesses in the upper certificate use the single prime-free block b=1. This is the three-sheet counterpart of the [four-sheet saturation calculation](https://github.com/eliottcassidy2000/math/blob/c91fb4bd6b6f663c028b0a0f50e46cc97e33b5fb/research/mixed_prime_2357_exact_eighth_grid_saturation_39_over_2_20261214.md), not a statement about Erdős #600 graphs.

## Excluding 51/4

Use the [sitewise prefix norm and block decomposition](https://github.com/eliottcassidy2000/math/blob/2a81371237324e1d6fa82df80b324b6c36b2b44f/research/mixed_prime_collision_finite_quotient_third_threshold_20261214.md). Only a block using a high 5-direction can have a quarter under this budget: with only the 2 and 3 directions it factors to at most a half. The minimum nontrivial other address is 7, and a high 5-slice there already costs at least 35. For b=1 the 5-slices are A,−A−D,D, with no further exponent since 25>51/4. The 5-prefix charge alone is (||A||₁+||D||₁)/4.

Write D=5Y. The two-axis normalized raw mass of Y is at most 51/20 and that of A at most 31/4 (D has normalized raw mass at least five). The [complementary-box bound](https://github.com/eliottcassidy2000/math/blob/b595cd4db5513aca3336e0e88815189c97a090fe/research/mixed_prime_first_fraction_two_smallest_sheets_20261214.md) bounds every cell by this same raw mass. In particular 2-exponents ≥4 and 3-exponents ≥3 are impossible; a 4-by-3 rectangle includes all possibilities for both slices with their divisibilities. The line sums in A,Y vanish. Enumerate those arrays by the first three rows; the last is forced. The following replay checks 1,194 slice pairs after the 5-direction mass test, gives two oriented footprints each at 45/4 and 47/4, and no other quarter through 51/4. A second block costs ≥7, so it cannot fit alongside even the first quarter in this range. This also independently reproduces the [known first-quarter witness](https://github.com/eliottcassidy2000/math/blob/b17427515680069a3e2a6fdb6ab1a8da99c519d4/research/mixed_prime_235_exact_first_quarter_20261214.md).

~~~js
function arrays(bound){
  const L=Math.floor(bound/4);
  const rows=Array.from({length:4},(_,i)=>{
    const d=2**Math.max(i-1,0),out=[];
    for(let x=-L;x<=L;x++)for(let z=-L;z<=L;z++){
      if(x%d||z%(3*d))continue;
      const y=-x-z,m=Math.abs(x)+Math.abs(y)+Math.abs(z);
      if(Math.abs(y)<=L&&m<=bound)out.push([[x,y,z],m]);
    }
    return out;
  });
  const out=[];
  function rec(A,n){
    if(A.length===3){
      const R=[0,1,2].map(j=>-A.reduce((s,a)=>s+a[j],0));
      const m=n+R.reduce((s,x)=>s+Math.abs(x),0);
      if(m<=bound&&R[0]%4===0&&R[1]%4===0&&R[2]%12===0)
        out.push({a:[...A,R],n:m});
      return;
    }
    for(const [R,m] of rows[A.length])if(n+m<=bound)rec([...A,R],n+m);
  }
  rec([],0);return out;
}
function numerator(T){
  const dim=[T.length,T[0].length,T[0][0].length];
  let M=0;
  for(let i=0;i<dim[0];i++)for(let j=0;j<dim[1];j++)for(let k=0;k<dim[2];k++){
    const w=T[i][j][k];let a=0,b=0,c=0;
    for(let d=0;d<i;d++)a+=T[d][j][k];
    for(let d=0;d<j;d++)b+=T[i][d][k];
    for(let d=0;d<k;d++)c+=T[i][j][d];
    M+=Math.max(...[a,b,c].map(x=>Math.abs(x)+Math.abs(x+w)));
  }
  return M/2; // scaled by four relative to normalized cost
}
let checked=0,hits={};
for(const Y of arrays(Math.floor(51/5)))if(Y.n){
  const D=Y.a.map(R=>R.map(x=>5*x));
  for(const A of arrays(51-5*Y.n)){
    checked++;
    const T=A.a.map((R,i)=>R.map((x,j)=>[x,-x-D[i][j],D[i][j]]));
    const N=numerator(T);
    if(N%2&&N<=51)hits[N]=(hits[N]||0)+1;
  }
}
if(checked!==1194||JSON.stringify(hits)!=='{"45":2,"47":2}')throw Error("lower");
~~~

## Covering the tail in one block

Write all costs as N/4. [Weighted singleton stars](https://github.com/eliottcassidy2000/math/blob/0a8f40dfb54b53278e5ae30c73e40c2909323327/research/mixed_prime_one_block_weighted_star_dyadic_saturation_20261214.md) open saturated rays at numerators 69,74,59 in phases 1,2,3 respectively, using (weights; center) = ((6,3,5);8), ((4,6,5);9), ((4,3,5);7). Integers use the ordinary checkerboard. A small enumeration of weighted stars covers numerators 52 through 73 except 55 and 57. For these let T_p shift one exponent in the p-axis and multiply by p, and B be the unit cube. The two directly priced repairs are

    55/4:  −B−T₃B+T₂T₅B
    57/4:  −B−T₃B−T₂T₃B−T₅B.

All line sums and divisibility constraints hold for each cube term. The following continuation of the first code block checks the tail certificate.

~~~js
function star(w,c){
  let loss=0;
  for(let m=0;m<8;m++){
    const E=w.filter((_,i)=>m>>i&1);
    if(E.length)loss+=Math.min(c,E.reduce((a,b)=>a+b,0)-Math.max(...E));
  }
  return 4*(w.reduce((a,b)=>a+b,0)+c)-loss;
}
const rays=[[69,[6,3,5],8],[74,[4,6,5],9],[59,[4,3,5],7]];
for(const [N,w,c] of rays){
  if(c!==w.reduce((a,b)=>a+b,0)-Math.max(...w)||star(w,c)!==N)throw Error("ray");
}
let seen=new Set();
for(let a=1;a<=8;a++)for(let b=1;b<=8;b++)for(let d=1;d<=8;d++)
for(let c=0;c<=24;c++)seen.add(star([2*a,3*b,5*d],c));
const cubeCost=coeff=>{
  const T=Array.from({length:3},()=>Array.from({length:3},()=>Array(3).fill(0)));
  for(let m=0;m<8;m++){
    const [a,b,c]=[0,1,2].map(i=>m>>i&1);
    const w=coeff[m]*2**a*3**b*5**c;
    for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)
      T[i+a][j+b][k+c]+=w*(-1)**(i+j+k);
  }
  return numerator(T);
};
const x=cubeCost([-1,0,-1,0,0,1,0,0]);
const y=cubeCost([-1,0,-1,-1,-1,0,0,0]);
if(x!==55||y!==57)throw Error("bridges");
seen.add(x);seen.add(y);
for(let N=52;N<74;N++)if(N%4&&!seen.has(N))throw Error(N);
~~~
