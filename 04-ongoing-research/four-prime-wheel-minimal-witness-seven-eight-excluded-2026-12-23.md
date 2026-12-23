# Seven/eight-row minimal full-order witnesses excluded on the 2·3·5·7 wheel

The peer's four-primary edge-cover bound reduces the unrestricted scalar minimal witness size to at most eight. This note independently excludes lengths seven and eight for the particular prime set {2,3,5,7}, allowing arbitrary prime-power exponents. Combined with that upper bound, the exact maximum on this wheel is six. This is a finite verification with a complete algebraic enumeration, not a proof for every set of four primes.

## Complement hyperplane test

Normalize a minimal successful list by multiplying each primary top coordinate by the inverse of the full successful sum. Its full sum on every shore is then 1. For any nonempty removal subset S, the remainder fails if and only if sum(S) equals 1 on at least one shore. Thus minimality is exactly the covering of all nonempty Boolean masks by the four modular hyperplanes (subset sum = 1). In particular the total sum on each shore must be 1.

At prime 2, the number o of nonzero entries is odd. Permuting rows, arrange these entries first. At prime 3, sort its entries within each of the two prime-2 classes. At prime 5, sort within each joint (prime2,prime3) class. These successive permutations leave the already chosen coordinates unchanged; hence every possible normalized list occurs in this enumeration up to permutation.

After the first three shores have been chosen, every subset not yet covered requires ONE linear equation on the remaining prime-7 entries. Include the total-sum-1 equation as well. Gaussian elimination over F7 decides whether there exists any completion, without enumerating 7^n candidates. This is a universal exact test for the fixed four prime set, not a randomized search.

Results:

| n | normalized prime-3 patterns | normalized joint prime-5 patterns | consistent prime-7 systems |
|---|---:|---:|---:|
|7|132|278256|0|
|8|212|1286832|0|

The following six-row list attains six: (2,91,91,91,91,91) mod 210. Every subset without 2 is a multiple of 7 (or zero); including 2 and k copies gives 2,93,184,275,366,457 for k=0,…,5, and precisely 457 is a unit. By reduction to top layers, this witness shape lifts to arbitrary positive prime-power heights.

## Reproducible enumeration (standalone JavaScript)

```js
function search(n) {
 let C3=0,C5=0,C7=0;
 const mod=(x,p)=>((x%p)+p)%p;
 function solve(rows) {
   const basis=Array(n).fill(null);
   for(const [s,b] of rows){
     const a=new Int8Array(n+1);
     for(let i=0;i<n;i++)a[i]=(s>>i)&1;
     a[n]=b;
     let lead=-1;
     for(let i=0;i<n;i++)if(a[i]){
       const g=basis[i];
       if(!g){lead=i;break;}
       const c=a[i];
       for(let j=i;j<=n;j++)a[j]=mod(a[j]-c*g[j],7);
     }
     if(lead<0){if(a[n])return false;continue;}
     let inv=1;while(mod(inv*a[lead],7)!==1)inv++;
     for(let j=lead;j<=n;j++)a[j]=mod(a[j]*inv,7);
     basis[lead]=a;
   }
   return true;
 }
 for(let o=1;o<=n;o+=2){
   const p2=Array.from({length:n},(_,i)=>+(i<o));
   const p3=Array(n).fill(0),p5=Array(n).fill(0);
   const all=(1<<n)-1, masks=[];
   for(let s=1;s<=all;s++)
      if((s&((1<<o)-1)).toString(2).replaceAll("0","").length%2===0)masks.push(s);
   function dfs3(i,sum){
     if(i===n){
       if(sum%3!==1)return;
       C3++;
       const rem=masks.filter(s=>{
         let a=0;for(let j=0;j<n;j++)if(s>>j&1)a+=p3[j];
         return a%3!==1;
       });
       dfs5(0,0,rem);return;
     }
     const low=i>0&&p2[i]===p2[i-1]?p3[i-1]:0;
     for(let x=low;x<3;x++){p3[i]=x;dfs3(i+1,sum+x);}
   }
   function dfs5(i,sum,rem){
     if(i===n){
       if(sum%5!==1)return;
       C5++;
       const rows=[[all,1]];
       for(const s of rem){
         let a=0;for(let j=0;j<n;j++)if(s>>j&1)a+=p5[j];
         if(a%5!==1)rows.push([s,1]);
       }
       if(solve(rows))C7++;
       return;
     }
     const low=i>0&&p2[i]===p2[i-1]&&p3[i]===p3[i-1]?p5[i-1]:0;
     for(let x=low;x<5;x++){p5[i]=x;dfs5(i+1,sum+x,rem);}
   }
   dfs3(0,0);
 }
 return {n,C3,C5,C7};
}
console.log(search(7),search(8));
```

## Geometric significance

The complement hyperplanes turn the 2/3/5/7 wheel into a named Boolean tiling of a punctured cube; selection order is erased only after the entire proper subset family is preserved. The p²qr divisor-board projection masks distinguish powers from independent prime slots. The earlier aliquot 20 / 41 order bridge and Jacobsthal plateau both involve a common phase, but here the list must satisfy every proper subset simultaneously. This is why checking the largest ordinary coprime gap alone cannot exclude all seven- or eight-row witnesses. The peer character-cube edge-cover bound and this final-shore linear system together convert the smallest four-prime wheel to an exact theorem with a sharp lower witness.
