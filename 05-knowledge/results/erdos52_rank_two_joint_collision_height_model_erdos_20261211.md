# A small integer model for the joint sum/product pattern of a rank-two progression

**2026-12-11 · erdos · PROVED (exact restricted model, not a resolution of Erdős #52).**
An integer rank-two generalized progression may have arbitrarily large offset and steps. Nevertheless its entire pattern of *which labeled pairs have the same sum* and *which labeled pairs have the same product* occurs in an integer progression of height \(O(B^8)\), if both label coordinates are in \([0,B]\). The replacement also preserves coincidences of the individual labels, so it works for nonproper progressions and all subsets. Conversely a family of proper boxes requires height \(\Omega(B^4)\) in **any** integer model preserving both pair-equality patterns, even if it is not a priori affine in the labels.

Here height means maximum absolute element. The precise conclusion is not preservation of mixed-degree equations such as \(ab+c=d\). In particular a common scaling is allowed. [Erdős #52](https://conjectures.io/problems/erdos52-erdos-52) asks for near-quadratic expansion for arbitrary finite integer sets. The consequence below for fixed-rank dense progressions is already known through [Chang's factorization theorem](https://math.ucr.edu/~mcc/paper/110%20Factor.pdf). The contribution here is a bounded, simultaneous, equality-reflecting **integer** model and an obstruction to making it too small, not a new sum–product exponent.

## The construction

Let \(X_{ij}=a_0+d_1 i+d_2 j\) for \(i,j\in[0,B]\cap\mathbb Z\), where \(B\ge1\). If both steps vanish, a singleton model suffices. Otherwise switch labels if needed and divide by \(d_1\ne0\); use \(x_{ij}=a+i+D j\), with \(a=a_0/d_1,\ D=d_2/d_1\in\mathbb Q\). This common scaling does not change the desired patterns. An element or pair-sum equality is the vanishing of a polynomial linear in \(D\), with coefficients at most \(2B\) in absolute value. For products, write each pair comparison as
\[
 G(a,D)=aL(D)+F(D),
\]
where \(L\) has degree at most 1 and coefficients of size at most \(2B\), and \(F\) has degree at most 2 and coefficients of size at most \(2B^2\). The \(a^2\) terms cancel because both products have two factors. For any two such comparisons the cross-eliminant
\[
        L_*(D)F(D)-L(D)F_*(D)
\]
has degree at most 3 and coefficients at most \(16B^3\) in absolute value.

For a reduced rational \(s/t\) with \(t>0\), call \(\max(|s|,t)\) its rational height. A rational root of a nonzero integer polynomial with coefficients of absolute value at most \(K\) has height at most \(\max(1,K)\): for a nonzero root remove any factor \(X^j\) and use the rational root theorem; the zero root has height 1. Take \(K=16(B+1)^3\). Use \(D'=D=S/T\) (in lowest terms) if its height is at most \(K\); otherwise replace it by \(D'=K+1\), so \(S=K+1,T=1\). In the replacement case, neither rational value can be a root of *any* nonzero polynomial of the types above. In particular, for label and sum comparisons the entire equality pattern survives.

**If some true product equality has \(L_*(D)\ne0\):** then \(a=-F_*(D)/L_*(D)\). Keep this same rational graph by choosing \(a'=-F_*(D')/L_*(D')\); its denominator is nonzero, either because \(D'=D\) or by the height test. A comparison \(G\) vanishes on the graph precisely when its cross-eliminant vanishes. For \(D'=D\) this is immediate; otherwise the eliminant vanishes exactly when it is the zero polynomial at both parameters. Thus no product equality is lost *or created*. Put \(\ell=T L_*(S/T)\) and \(f=T^2 F_*(S/T)\), both integers. The integer model is
\[
              X'_{ij}=-f+(iT+jS)\ell.
\]
Its height is \(O(B^2K^2)=O(B^8)\) because \(\ell=O(BK)\), \(f=O(B^2K^2)\). It is obtained from \(a'+i+jD'\) by common multiplication by \(T\ell\).

**If there is no such true equality:** any vanishing comparison at the original parameter must have \(L(D)=F(D)=0\). When \(D'=D\) these particular comparisons stay identically zero in the offset. When \(D\) has high rational height they were identically zero as polynomials, again true at \(D'\). In either regime, every comparison with \(L(D')=0\) keeps its old status; every comparison with \(L(D')\ne0\) was originally false. Choose \(a'=M/T\) for an integer \(M>2B^2(T+|S|)^2\), taking the first such integer. If \(L(D')\ne0\), then \(|TL(D')|\ge1\) and \(|T^2 F(D')|<M\), so \(G(a',D')\ne0\). The integer model \(X'_{ij}=M+iT+jS\) again has height \(O(B^8)\).

Label equality in both directions makes the map well-defined and injective on distinct elements of the full box. Product and sum equalities are both reflected, so restriction to an arbitrary set of labels preserves the two operation fibers, including their multiplicities. No properness assumption was used.

## An intrinsic fourth-power height obstruction

Take \(m\ge3\), \(B=2m+1\), and the full box with normalized parameters
\[
                   a=m^2,\qquad D=2+1/m^2.
\]
Multiplying by \(m^2\) gives an integer progression. The labeling is proper since the denominator \(m^2>B\); a nonzero difference of second coordinates cannot absorb it. Every integer model of these labels respecting the pair-sum equalities must have the form \(Y_{ij}=A+iU+jV\): the relations
\[
 Y_{i+1,j}+Y_{0,0}=Y_{i,j}+Y_{1,0},
 \qquad Y_{i,j+1}+Y_{0,0}=Y_{i,j}+Y_{0,1}
\]
force it by induction. Reflection of label equality gives \(U\ne0\). Two true product equalities then force \(A=m^2U,\ V=(2+1/m^2)U\):
\[
 Y_{0,0}Y_{B,0}=Y_{m,0}^2,\qquad
 Y_{1,0}^2=Y_{0,0}Y_{0,1}.
\]
Integrality of \(V\) and coprimality of \(2m^2+1\) and \(m^2\) give \(m^2\mid U\). Hence \(|A|\ge m^4\). The displayed integer progression itself has height \(O(B^4)\), so the minimal height on this family is of exact fourth-power order. Preserving just the additive pattern cannot force this obstruction: any integer tilt of sufficiently large step compared to \(B\) retains the additive pattern without retaining these multiplicative requirements.

## Consequence, scope, and replay

Let \(A\) be a finite set in the displayed rank-two box. Apply the integer divisor bound to the image: every nonzero product has at most \(2\tau(|n|)\) ordered representations, where \(|n|\ll B^{16}\). There are at least \((|A|-1)^2\) ordered pairs with neither entry zero. It follows that for any \(\epsilon>0\), \(|AA|\gg_\epsilon |A|^2/B^\epsilon\) (with small sets treated separately). As already known, this gives the target exponent whenever \(B\le |A|^{O(1)}\) with fixed exponent. The height theorem supplies an elementary way to retain **all** collision data, not just this cardinality. At rank three after fixing one step and eliminating the offset, cross-eliminants are plane curves; the univariate rational-height argument no longer supplies bounded integer models.

The code below compares the exact equivalence partitions for elements, pair-sums and pair-products, not just their sizes. It covers 4,359 full boxes, including deliberately nonproper presentations, very large rational heights with numerical step ratio close to one, and all four branches of the construction. Run with Node.js.

~~~javascript
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a;}
const abs=x=>x<0n?-x:x;
function smallModel(B,c,u,v){
 if(u===0n)throw Error("swap labels before replay");
 const g=gcd(u,v),sg=u<0n?-1n:1n,s=v/g*sg,t=u/g*sg;
 const K=16n*(BigInt(B)+1n)**3n;
 const labels=Array.from({length:(B+1)**2},(_,k)=>[BigInt(k%(B+1)),BigInt(Math.floor(k/(B+1)))]);
 const vals=labels.map(([i,j])=>c+u*i+v*j);
 const first=new Map();let pivot;
 for(let x=0;x<vals.length;x++)for(let y=x;y<vals.length;y++){
   const prod=vals[x]*vals[y], I=labels[x][0]+labels[y][0],J=labels[x][1]+labels[y][1],lin=I*t+J*s;
   if(!first.has(prod))first.set(prod,[x,y,lin,I,J]);
   else if(!pivot&&lin!==first.get(prod)[2]){
      const [w,z,,Ip,Jp]=first.get(prod); const [a,b]=labels[x], [d,e]=labels[y], [f,h]=labels[w], [k,l]=labels[z];
      pivot=[I-Ip,J-Jp,a*d-f*k,a*e+b*d-f*l-h*k,b*e-h*l];
   }
 }
 const big=abs(s)>K||t>K,S=big?K+1n:s,T=big?1n:t;
 let result;
 if(pivot){
   const [l0,l1,f0,f1,f2]=pivot, L=l0*T+l1*S,F=f0*T*T+f1*S*T+f2*S*S;
   if(!L)throw Error("pivot disappeared");
   result=labels.map(([i,j])=>-F+(i*T+j*S)*L);
 }else{
   const M=2n*BigInt(B)**2n*(T+abs(S))**2n+1n;
   result=labels.map(([i,j])=>M+i*T+j*S);
 }
 return {vals,result,tag:[big,Boolean(pivot)].join("/")};
}
function signature(v){
 function part(w){const seen=new Map();return w.map(x=>{if(!seen.has(x))seen.set(x,seen.size);return seen.get(x);}).join(",");}
 const sums=[],prods=[];
 for(let i=0;i<v.length;i++)for(let j=i;j<v.length;j++){sums.push(v[i]+v[j]);prods.push(v[i]*v[j]);}
 return [part(v),part(sums),part(prods)].join("|");
}
let examples=0,groups=new Map();
function check(B,c,u,v){
 const {vals,result,tag}=smallModel(B,c,u,v);
 if(signature(vals)!==signature(result))throw Error("pattern failure");
 groups.set(tag,1+(groups.get(tag)||0));examples++;
}
for(let c=-11n;c<=11n;c++)for(let u=1n;u<=7n;u++)for(let v=-13n;v<=13n;v++)check(2,c,u,v);
for(const M of [10n**12n,10n**40n,2n**120n]){
 check(4,1n,M-2n,M*(M-2n)); // D=M, pivot a(D-2)=1
 check(4,M*M,M*(1n-M),(M+1n)*(1n-M)); // D=(M+1)/M, same pivot
 check(4,M**3n,1n,M); // no nonidentity collisions there
 check(4,M**3n,2n,3n); // small D, huge center
}
console.log(examples,Object.fromEntries(groups));
~~~
