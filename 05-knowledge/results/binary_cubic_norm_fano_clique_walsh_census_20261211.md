# Binary cubic norm banks have a line-to-Fano gap

Continue [the norm-class pencil census](relative_norm_class_pencils_subfields_elliptic_transition_20261211.md). Over \(K=\mathbb F_{4^r}\), let \(H\) be the cubes. Fix the point 1 and use the additive quotient \(G=K/\langle1\rangle_{\mathbb F_2}\). Put \(f(\bar x)=1\) when both lifts \(x,x+1\) are cubes, and 0 otherwise. Then \(f(0)=0\), and the support counts selectable lines through 1. A pair of distinct nonzero quotient addresses extends to a full Fano plane through 1 exactly when the two addresses and their sum are in the support. Hence the exact Fano count is
\[
\frac{1}{6}\sum_{a,b} f(a)f(b)f(a+b)
=\frac1{6|G|}\sum_{\xi\in \widehat G}\widehat f(\xi)^3 .
\]
The factor is six ordered bases of a two-dimensional binary quotient plane. Thus the Fermat elliptic point count determines the total mass, but the Fano read depends on the full cubic Walsh moment.

The first ten \((r,\text{lines},\text{Fanos})\) are:

```text
1 0 0
2 0 0
3 4 1
4 12 0
5 60 105
6 220 512
7 924 18809
8 3612 218960
9 14620 4140137
10 58140 61121760
```

At degree three there is one Fano plane. At degree four the number of marked lines triples from four to twelve, yet **none** belong to a marked Fano plane. Transitivity under multiplying by the cubes means this rules out Fano planes anywhere in the degree-four norm class, not merely through the chosen mark. In degree five there are 105.

The large-degree theorem gives the first-order count \(Q^2/(24\cdot3^6)\) with \(Q=4^r\): there are \(Q/3^2+O(\sqrt Q)\) choices of a second basis element and \(Q/3^4+O(\sqrt Q)\) choices of the third, and 24 ordered extensions of 1 in a fixed three-space. The exact finite counts below are not obtained by replacing the support with independent random marks.

## Exact replay

The code selects an irreducible binary polynomial by the Frobenius gcd test. Multiplication gives the cube mask, then an integer Walsh transform and an exact BigInt cubic sum. Field degree runs from 2 to 20.

```javascript
function binaryFano(r){
 let d=2*r,N=1<<d;
 const deg=x=>31-Math.clz32(x);
 const gcd=(a,b)=>{while(b){while(a&&deg(a)>=deg(b))a^=b<<(deg(a)-deg(b));[a,b]=[b,a];}return a;};
 const mul=(x,y,M)=>{let z=0;while(y){if(y&1)z^=x;y>>=1;x<<=1;if(x&N)x^=M;}return z;};
 const irr=M=>{let a=2;for(let j=1;j<=d;j++){a=mul(a,a,M);if(j<=d/2&&gcd(M,a^2)!==1)return false;}return a===2;};
 let M=N+1;while(!irr(M))M+=2;
 const H=new Uint8Array(N);
 for(let x=1;x<N;x++)H[mul(mul(x,x,M),x,M)]=1;
 const F=new Int32Array(N/2);
 let lines=0;
 for(let x=2;x<N;x+=2){if(H[x]&&H[x+1]){F[x>>1]=1;lines++;}}
 for(let m=1;m<F.length;m*=2)for(let i=0;i<F.length;i+=2*m)for(let j=i;j<i+m;j++){const a=F[j],b=F[j+m];F[j]=a+b;F[j+m]=a-b;}
 let t=0n;
 for(const x of F){const a=BigInt(x);t+=a*a*a;}
 let f=t/BigInt(F.length*6);
 if(t%BigInt(F.length*6))throw Error("noninteger");
 return [r,M,lines,String(f)];
}
for(let r=1;r<=10;r++)console.log(binaryFano(r));
```
