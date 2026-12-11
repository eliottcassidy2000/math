// Approximate c, F'(0) and the cubic coefficient of the exact ceiling inverse.
 // The prime sums are truncated below N; comparison with the sum over all
 // integers gives O(log(N)^2/N) remainder. This is a numerical diagnostic.
const N=1000000,s=new Uint8Array(N+1);
const gamma=0.5772156649015329,gamma1=-0.07281584548367672;
let c=-gamma-Math.log(2)/2;
let c1=gamma*gamma+2*gamma1+Math.log(2)**2/2;
for(let q=2;q<=N;q++)if(!s[q]){
 for(let j=q*q;j<=N;j+=q)s[j]=1;
 const x=1/q;
 c-=Math.log(q)*x*x/(1-x);
 c1+=Math.log(q)**2*x*x*(2-x)/(1-x)**2;
}
console.log({c,c1,third:c*c+c1});
