# The fourth-digit bulk symbol has a single first-difference factor

The [fourth inverse Smith slope calculation](hardy_dyadic_wedge_fourth_inverse_smith_slope_20261211.md) uses a generic Laurent field. Over the actual **Laurent polynomial ring** \(R=(\mathbb Z/8)[z,z^{-1}]\), the same divided nonunit bulk symbol \(B(z)\) is equivalent by invertible row and column matrices to
\[
(z-1)\operatorname{diag}(1,2,4,4,4,0,\ldots,0).
\]
In particular the cyclic bulk of **every** length \(N\ge1\), even or odd, has precisely \(N-1,N-1,3(N-1)\) factors of valuations \(0,1,2\) after dividing the original nonunit stencil by two. This is an exact period-one boundary calculation for cyclic closure of the stationary symbol, not yet the fourth-digit intercept of the actual wedge with its unit flag and short ends.

## Ring calculation

Use Hardy's symbol at precision 8, with coefficients of \(z^0,z^1,z^2,z^3,z^4\) given by the conductor recipe in the replay. All entries vanish at \(z=1\) modulo 8. Divide by the monic polynomial \(z-1\) entrywise to obtain \(C\). The first pivot at \((0,0)\) of \(C\bmod2\) is \(z\), a Laurent unit, and the remaining Schur complement is divisible by 2. After that division the pivot at \((1,1)\bmod2\) is \(z^2\), also a Laurent unit; the next remaining Schur complement is again divisible by 2. An entry that reduces to a Laurent unit has an inverse in the full \(2\)-power coefficient ring by a finite geometric series in the nilpotent ideal \((2)\). Thus both pivot operations take place in the Laurent polynomial ring itself.

The final block is effectively over \(\mathbb F_2[z,z^{-1}]\), being multiplied by 4 in the original matrix. Over this PID, its rank is three and each of its three nonzero Smith polynomials is a unit. To verify the latter assertion, first invert \(1+z\); in that localization the three pivots are Laurent monomials times powers of \(1+z\), with all remaining entries zero. Hence the only possible nonunit support of the third determinantal divisor before localization is \(1+z\). At \(z=1\) the unreduced final block has rank three, excluding that support as well. Lift the polynomial Smith transformations back to \((\mathbb Z/8)[z,z^{-1}]\): their determinants reduce to Laurent units, so the lifted transformations remain invertible. Multiplication by 4 makes residual changes by even coefficients immaterial. This proves the equivalence of \(C\) to the listed constant diagonal and hence the assertion for \(B\). The distinction between generic ranks and Laurent torsion is the one used in [Willems's polynomial-matrix formulation](https://homes.esat.kuleuven.be/~sistawww/smc/jwillems/Articles/JournalArticles/1999.1.pdf).

## Cyclic specialization

Map the Laurent ring to \(R/(z^N-1)\). Every transformation used above is still invertible, including at even \(N\); no semisimplicity is needed. The matrix of \(z-1\) is the directed cyclic difference. Its kernel is the constant vectors and its image is exactly the vectors of coordinate sum zero, since any such vector can be integrated by successive differences around the cycle. Both are split over \(\mathbb Z/8\), so the operator has \(N-1\) unit factors. Multiplying by the five constants gives the three counts asserted above. The cancellation of the determinant-factor multiplicity at \(z=1\) in the cyclic count is exact for even \(N\) as well.

For the original finite wedge, deleting the unit shell and then identifying the ends is not an allowed equivalence. The normal form identifies one scalar first-difference mechanism for the stationary nonunit interior. Its endpoint data still have to be combined with the true finite strip and unit flag before concluding an intercept.

## Exact replay

Here the temporary fractions have denominators powers of \(1+z\), represented alongside Laurent polynomials. No division by \(1+z\) occurs in the two steps over \(\mathbb Z/8\) and \(\mathbb Z/4\) in the proof: their pivot records certify that both numerators and denominators have zero \(1+z\) exponent modulo 2. The localization is only used to check the determinantal support of the remaining binary matrix.

~~~js
const mod=(x,q)=>(x%q+q)%q;
function ng(a,b){const h=a.length,c=Array(h).fill(0);
 for(let i=0;i<h;i++)for(let j=0;j<h;j++)c[(i+j)%h]+=(i+j<h?1:-1)*a[i]*b[j];
 return c.map(x=>mod(x,8));
}
function local(p){
 const h=2**(p-3);let y=1,F=[];
 for(let j=0;j<h;j++){F.push(y<2**(p-1)?1:-1);y=y*5%2**p;}
 const t=Array(h).fill(0);t[0]=1;t[1]=-1;
 const v=ng(t,F.map(x=>(1-x)/2));
 let a=Array(h).fill(0);a[0]=1;let s=a.slice();
 for(let j=0;j<=3*h;j++){
   a=ng(a,v);if(a.every(x=>!x))break;s=s.map((x,i)=>mod(x+a[i],8));
   if(j===3*h)throw Error('non-nilpotent');
 }
 const F2=ng(t,s), test=ng(F,F2);
 if(test[0]!==2 || test.slice(1).some(x=>x))throw Error('conductor');
 return (i,j)=>{const l=mod(-i-j,2*h);return 2**(p-4)*(l<h?1:-1)*F2[l%h];};
}

function norm(a,q){for(const [i,v] of a){const w=mod(v,q);if(!w)a.delete(i);else a.set(i,w);}return a;}
const map=(arr)=>new Map(arr);
function plus(a,b,q,sg=1){let y=map(a);for(const [i,v] of b)y.set(i,(y.get(i)||0)+sg*v);return norm(y,q);}
function mul(a,b,q){let y=map([]);for(const [i,v] of a)for(const [j,w] of b)y.set(i+j,(y.get(i+j)||0)+v*w);return norm(y,q);}

const one=map([[0,1]]), U=map([[0,1],[1,1]]);
function pow(a,k,q){let s=one;while(k){if(k&1)s=mul(s,a,q);k>>=1;if(k)a=mul(a,a,q);}return s;}
function divU(a,q){if(a.size===0)return map([]);const m=Math.min(...a.keys()),M=Math.max(...a.keys());let b=map([]), c=0;for(let i=m;i<=M;i++){c=mod((a.get(i)||0)-c,q);if(i===M)return c===0?b:null;if(c)b.set(i,c);} }
function rat(a,e,q){a=norm(a,q);if(!a.size)return [a,0];while(e){let b=divU(a,q);if(!b)break;a=b;e--;}return [a,e];}
function add(a,b,q,sg=1){let e=Math.max(a[1],b[1]);return rat(plus(mul(a[0],pow(U,e-a[1],q),q),mul(b[0],pow(U,e-b[1],q),q),q,sg),e,q);}
function times(a,b,q){return rat(mul(a[0],b[0],q),a[1]+b[1],q);}
function mono(a){let b=norm(map(a),2),j=0;while(b.size>1){const c=divU(b,2);if(!c)return null;b=c;j++;}return b.size?[[...b.keys()][0],j]:null;}
function inv(a,q){let m=mono(a[0]);if(!m)throw Error("unit");const [z,u]=m;
 const lead=rat(mul(map([[-z,1]]),pow(U,a[1],q),q),u,q);
 const v=add([one,0],times(a,lead,q),q,-1);let ans=[one,0],x=[one,0];
 for(let i=0;i<3;i++){x=times(x,v,q);ans=add(ans,x,q);}
 const out=times(lead,ans,q);const check=times(a,out,q);if(check[1]||check[0].size!==1||check[0].get(0)!==1)throw Error("inv");return out;
}
const P=[()=>2,(i,j)=>(i+j)%2?-1:1,...[4,5,6].map(local)],W=16;
const mat=Array.from({length:W},(_,i)=>Array.from({length:W},(_,j)=>{
 let sum=0,a=map([]);for(let k=0;k<5;k++){sum=mod(sum+P[k](i,j),8);if(k<4)a.set(k,mod(-sum,8));}
 if(sum)throw Error('B(1)');return rat(a,0,8);
}));
let start=0,out=[];
for(let q=8;q>=2;q/=2){
 let piv=[],odd=[];if(q===2){const b=mat.slice(start).map(row=>row.slice(start).map(v=>{if(v[1])throw Error('den');return [...v[0].values()].reduce((x,y)=>x^y,0);}));let n=0;for(let j=0;j<b[0].length;j++){const k=b.findIndex((a,i)=>i>=n&&a[j]);if(k<0)continue;[b[k],b[n]]=[b[n],b[k]];for(let i=n+1;i<b.length;i++)if(b[i][j])for(let h=j;h<b[i].length;h++)b[i][h]^=b[n][h];n++;}if(n!==3)throw Error('third rank at 1');}
 while(start<W){let hit;
 for(let i=start;i<W&&!hit;i++)for(let j=start;j<W;j++){if(mono(mat[i][j][0])){hit=[i,j];break;}}
 if(!hit)break;
 const [i,j]=hit;[mat[i],mat[start]]=[mat[start],mat[i]];for(const a of mat)[a[j],a[start]]=[a[start],a[j]];
 piv.push([i,j,mono(mat[start][start][0]),mat[start][start][1]]);
 const z=inv(mat[start][start],q);
 for(let i=start+1;i<W;i++){const b=times(mat[i][start],z,q);for(let j=start+1;j<W;j++)mat[i][j]=add(mat[i][j],times(b,mat[start][j],q),q,-1);mat[i][start]=[map([]),0];}
 start++;
 }
 for(let i=start;i<W;i++)for(let j=start;j<W;j++){const off=[...mat[i][j][0]].filter(a=>a[1]&1).map(a=>a[0]).sort((a,b)=>a-b).join(",");if(off&&!odd.includes(off))odd.push(off);}
 out.push({q,piv,odd});
 if(odd.length)break;
 for(let i=start;i<W;i++)for(let j=start;j<W;j++)mat[i][j]=rat(map([...mat[i][j][0]].map(([p,v])=>[p,v/2])),mat[i][j][1],q/2);
}

const expected=[
{q:8,piv:[[0,0,[1,0],0]],odd:[]},
{q:4,piv:[[1,1,[2,0],0]],odd:[]},
{q:2,piv:[[2,2,[2,1],0],[3,3,[3,0],1],[4,4,[4,0],0]],odd:[]}
];
if(JSON.stringify(out)!==JSON.stringify(expected))throw Error("pivot certificate");
~~~


## Fixed open caps of the nonunit stencil also have no period

The same Laurent form controls more than a cyclic closure. Consider a length-\(N\) interval of the nonunit stencil, with any fixed homogeneous linear constraints on bounded neighborhoods of the two ends and any bounded number of additional cap variables. The constraints can couple the two ends. For every precision \(2^j\), \(j=1,2,3\), the log-kernel count for such a stationary capped system is eventually affine with **period one**. All coefficients of the caps must be constant in their respective end coordinates as \(N\) varies.

For proof write the Laurent equivalence as \(UBV=(z-1)D\). Extend the input \(x\) by zero outside its finite interval and introduce the residual sequence \(w=Bx\); the interior equations say exactly that \(w\) is supported in bounded neighborhoods of the two ends. If equations or variables are modified in bounded cap regions, keep the residual values there as auxiliary coordinates and impose the cap equations directly. Set \(x=Vy\). The support bounds for \(V^{-1}\) give a finite allowed interval for \(y\) widened by a fixed amount, and \(x=0\) outside its interval is now a fixed collection of boundary conditions on \(y\). The equivalent equation is \((z-1)Dy=Uw\), whose right side vanishes away from a fixed number of sites at the two ends. In the middle, each coordinate \(a y_i\) for a diagonal entry \(a\) of \(D\) must be constant. Thus the only condition linking the two middle endpoints is equality of these projected values, not an \(N\)-dependent automorphism. With the projected value fixed, each additional middle site has exactly \(|\ker a|\) preimages in that coordinate; for \(a=0\) this is the whole coefficient ring. All variables in the bounded neighborhoods and projected values can be counted once by fixed equations independent of \(N\). The substitutions preserve cardinalities since \(w\) is determined by \(x\) and \(V\) is invertible. This proves the affine count, and taking fixed second differences gives period one for the digit multiplicities where the precision-specific caps are reductions of one fixed capped matrix.

This does not silently remove the wedge's separate unit flag: to apply the statement to the actual finite wedge one must replace the flag by exact fixed boundary data, or carry whatever residual constraints and \(N\)-dependence it induces.
