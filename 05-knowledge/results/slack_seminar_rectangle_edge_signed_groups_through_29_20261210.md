# Odd edge rungs 15 through 29 have full signed symmetry

The [split-place theorem](slack_seminar_rectangle_edge_general_independent_signs_20261210.md) does not require a place to split completely. It only needs an **unramified** place at which exactly one root has odd valuation. This extends the method beyond dimensions with \(2n-1\) prime.

Let \(f_n((m+n+1)^2)=Q_{2n+1}(m)\), and let \(n<p<2n\) be prime. Put \(t=2n-p\), necessarily odd, \(u=m+n+1\), and write \(Q_{t+1}(u-(t+2)/2)=uR(u^2)\). Then
\[
p f_n(T)\equiv -2T(T^{(p-1)/2}-1)R(T)\pmod p .
\]
Indeed, after multiplying by \(p\), the terms with binomial index below \(p\) vanish. At index \(p+j\) the factorial contributes \((p-1)!\,j!\) after removing \(p\), and the first \(p\) factors contribute \(m^p-m\). Summing the remaining indices gives \(-2(m^p-m)Q_{t+1}(m)\). The two centers coincide mod \(p\), giving the displayed formula.

The right side is squarefree exactly when \(R\) is squarefree and has no root at zero or at a nonzero square in \(\mathbf F_p\). Under those conditions all roots of the scaled polynomial lift to the maximal unramified extension of \(\mathbf Q_p\), even if some residual factors are nonlinear. Exactly one root has valuation one since the constant is \(p(-1)^n\) and the other roots are units. Transitivity of the unsigned group then separates the \(n\) square classes. This needs neither total splitting nor a new rational norm character at that rung.

## Certificates

In each row below the unsigned primitive polynomial is irreducible at the first prime, a linear factor times an irreducible factor of degree \(n-1\) at the second, and yields a transposition by powering the cycle type at the third. Indeed the cycle types in that column have one even cycle, a 2-cycle. Transitivity plus an \((n-1)\)-cycle makes the group doubly transitive; conjugating the transposition then gives the full \(S_n\). At the last prime the normalized integral polynomial has squarefree reduction, unit leading coefficient and constant valuation one, giving the full signed group \(B_n\) by the valuation argument.

| Odd rung | Irreducible prime | \((1,n-1)\) prime | Transposition certificate | Unramified sign prime |
|---:|---:|---:|---|---:|
| 15 | 19 | 31 | 43: 1+1+2+3 | 11 |
| 17 | 67 | 23 | 11: 1+1+1+1+1+1+2 | 11 |
| 19 | 41 | 31 | 13: 1+1+1+1+1+1+1+2 | 11 |
| 21 | 37 | 23 | 11: 1+1+1+1+1+1+1+1+2 | 11 |
| 23 | 31 | 109 | 37: 1+1+2+7 | 17 |
| 25 | 61 | 191 | 13: 1+1+1+1+1+1+1+2+3 | 13 |
| 27 | 137 | 31 | 43: 2+11 | 17 |
| 29 | 67 | 41 | 17: 1+1+1+1+1+1+1+1+1+2+3 | 17 |

For example, the 29th rung uses the nonsplit reduction at 17 with factors of degrees \(1,1,1,1,1,1,1,1,1,2,3\). The higher-degree factors do not interfere with the one distinguished odd valuation. What matters is retaining unramifiedness while isolating one root, not achieving total split.

## Replay (plain JavaScript)

The normalized coefficient lists are low to high. The replay checks reductions of the unsigned polynomials and the simple odd-valuation criterion; their coefficients come from the displayed binomial formula.

~~~js
const poly=[["-42567525","154685952","-84247072","15999984","-1358786","56056","-1092","8"],["638512875","-2371092480","1340510208","-270583040","25332736","-1224080","31304","-400","2"],["-97692469875","369279959040","-215030596608","45467473216","-4570796256","246240852","-7466264","126888","-1122","4"],["9280784638125","-35608323686400","21238944804864","-4658872206080","494579811904","-28863254160","985068604","-20051840","238374","-1520","4"],["-2143861251406875","8330868287078400","-5069457330499584","1145714005970688","-126997694567744","7882194690128","-293646298764","6783018088","-97416154","842688","-4004","8"],["147926426347074375","-581203315497369600","359722523937079296","-83341525797421056","9568958548441600","-623740682867456","24867760904320","-631214078096","10359517630","-109061216","708400","-2576","4"],["-48076088562799171875","190726617799065600000","-119782397909119795200","28340586523434811392","-3350647922515379200","227330300962061440","-9568336683807200","261354427007320","-4740902154950","57384235480","-456513200","2284360","-6500","8"],["9086380738369043484375","-36357537068372459520000","23126174364483226828800","-5571269248595880001536","675211498626623841792","-47366027132194833920","2084217344163339840","-60381766019100960","1184456317270470","-15927427938240","146462195880","-902597280","3554460","-8064","8"]];
const checks=[[7,[19,[7]],[31,[1,6]],[43,[1,1,2,3]]],[8,[67,[8]],[23,[1,7]],[11,[1,1,1,1,1,1,2]]],[9,[41,[9]],[31,[1,8]],[13,[1,1,1,1,1,1,1,2]]],[10,[37,[10]],[23,[1,9]],[11,[1,1,1,1,1,1,1,1,2]]],[11,[31,[11]],[109,[1,10]],[37,[1,1,2,7]]],[12,[61,[12]],[191,[1,11]],[13,[1,1,1,1,1,1,1,2,3]]],[13,[137,[13]],[31,[1,12]],[43,[2,11]]],[14,[67,[14]],[41,[1,13]],[17,[1,1,1,1,1,1,1,1,1,2,3]]]];
const local=[11,11,11,11,17,13,17,17];
function factors(L,p){
 const z=x=>(x%p+p)%p, inv=[0,1];for(let i=2;i<p;i++)inv[i]=z(-Math.floor(p/i)*inv[p%i]); const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
 const modpoly=(a,b)=>{a=a.slice();while(a.length>=b.length){const s=z(a.at(-1)*inv[b.at(-1)]),j=a.length-b.length;for(let i=0;i<b.length;i++)a[j+i]=z(a[j+i]-s*b[i]);trim(a);}return a;};
 const gcd=(a,b)=>b.length?gcd(b,modpoly(a,b)):a;
 const multiply=(a,b)=>{if(!a.length||!b.length)return [];const c=Array(a.length+b.length-1).fill(0);a.forEach((v,i)=>b.forEach((w,j)=>c[i+j]=z(c[i+j]+v*w)));return trim(c)};
 const f=trim(L.map(c=>Number(BigInt(c)%BigInt(p))).map(z)),d=f.length-1;if(d!==L.length-1||gcd(f,trim(f.slice(1).map((c,i)=>z(c*(i+1))))).length>1)return null;
 const pow=(a,n)=>{let res=[1];while(n){if(n&1)res=modpoly(multiply(res,a),f);n>>=1;if(n)a=modpoly(multiply(a,a),f);}return res;};
 let x=[0,1],cts=[0],ans=[];for(let i=1;i<=d;i++){x=pow(x,p);const g=x.slice();while(g.length<2)g.push(0);g[1]=z(g[1]-1);let c=gcd(f,trim(g)).length-1;for(let j=1;j<i;j++)if(i%j===0)c-=j*cts[j];cts[i]=c/i;for(let j=0;j<cts[i];j++)ans.push(i);}return ans;
}
checks.forEach(([n,...cs],i)=>{
  const f=poly[i];
  for(const [q,degrees] of cs){
    if(String(factors(f,q))!==String(degrees)) throw Error("bad factorization");
  }
  const p=local[i],constant=BigInt(f[0]),b=BigInt(p);
  if(!factors(f,p)||constant%b!==0n||constant%(b*b)===0n)
    throw Error("bad unramified sign prime");
});
console.log("Eight signed groups certified");
~~~
