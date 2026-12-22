// Exact nonarchimedean lag address law for biased-top Rule210.
function gcd(a,b){while(b)[a,b]=[b,a%b];return a<0n?-a:a}
function F(a,b=1n){if(b<0n){a=-a;b=-b}let g=gcd(a,b);return {a:a/g,b:b/g}}
const add=(x,y)=>F(x.a*y.b+y.a*x.b,x.b*y.b),sub=(x,y)=>F(x.a*y.b-y.a*x.b,x.b*y.b),mul=(x,y)=>F(x.a*y.a,x.b*y.b),div=(x,y)=>F(x.a*y.b,x.b*y.a);
function pow(x,n){return F(x.a**BigInt(n),x.b**BigInt(n))}
function val(x,l){if(x.a===0n)return Infinity;let a=x.a<0n?-x.a:x.a,b=x.b,v=0;while(a%l===0n){a/=l;v++}while(b%l===0n){b/=l;v--}return v}
function product(p,h){let mu=sub(mul(F(2n),p),F(1n)),r=F(1n),i=0;for(let j=0;(1<<j)<=h;j++)if(h>>j&1){r=mul(r,add(F(1n),mul(pow(mu,1<<i),pow(p,1<<j))));i++}return r}
function corr(p,P){let mu=sub(mul(F(2n),p),F(1n));return sub(F(1n),mul(div(mul(F(2n),sub(F(1n),p)),mu),sub(P,F(1n))))}
let c=0,dec=0;
for(let [a,b,l] of [[2n,3n,2n],[3n,4n,3n],[3n,5n,3n],[4n,5n,2n],[5n,6n,5n],[7n,10n,7n],[9n,10n,3n],[8n,15n,2n],[15n,17n,3n],[5n,13n,5n]]){
 let p=F(a,b),e=val(p,l),P=Array.from({length:64},(_,h)=>product(p,h)),C=P.map(x=>corr(p,x)),mu=sub(mul(F(2n),p),F(1n));
 for(let h=0;h<64;h++){
   let z=P[h],got=0,i=0;
   while(z.a!==z.b){let v=val(sub(z,F(1n)),l)/e;if(!Number.isInteger(Math.log2(v)))throw Error('decode');got+=v;z=div(z,add(F(1n),mul(pow(mu,1<<i),pow(p,v))));i++}
   if(got!==h)throw Error('recovered lag');dec++;
   for(let j=0;j<h;j++){let r=val(F(BigInt(h-j)),2n),v=e*2**r;
     if(val(sub(P[h],P[j]),l)!==v||val(sub(C[h],C[j]),l)!==v+val(F(2n),l))throw Error('address law');c++
   }
 }
}
console.log({valuations:c,exactDecodings:dec});
let heights=0;
for(let [a,b,l] of [[1n,12n,3n],[5n,12n,3n],[7n,20n,5n],[11n,24n,3n],[13n,40n,5n],[1n,56n,7n],[17n,72n,3n]]){
let p=F(a,b),d=val(F(b),2n),e=val(F(b),l);
for(let h=0;h<128;h++){let P=product(p,h),A=-val(P,l)/e,B=-val(P,2n);if(B-(d-1)*A!==h)throw Error('height recovery');heights++}
}console.log({twoDenominatorDecodings:heights});
