# Sharper discrete crossing lowers the seven-octahedral cutoffs

Use the [certified graph masses and inherited bounds](https://github.com/eliottcassidy2000/math/blob/83ba967070a1db7793d68c051c07a802e01656d8/05-knowledge/results/pollock_seven_two_sided_bounds_20261209/README.md) from the preceding seven-term pass based on [Brady's quaternion method](https://arxiv.org/abs/1509.04316). In the third collision term, the two geometric tails cannot both start at their peak.

Let r=5^(-3/16), let ξ be the real crossing of A r^j and B r^(-j), and put u=ξ−floor(ξ). The exact sum over all integer levels is sqrt(AB) times (r^u+r^(1−u))/(1−r). This holds at integral ξ as well: one tail includes the peak and the other starts one level away. The convex numerator is largest at an endpoint, with value 1+r. Exact integer comparison 5^3·37^16>50^16 gives r<37/50, so the factor is less than 87/13, replacing 8.

Reuse the other collision terms, selectors, and graph masses. The final exponential enclosure below uses 48 positive Taylor terms in the reciprocal, rather than eight, and directed logs. The replay preserves the inherited monotonicity checks.

| Form | Sufficient log M | Upper bound on normalized criterion | Sufficient log N |
|---|---:|---:|---:|
| 29,33,49 (unconditional, uniform) | 624404 | 0.999901014 | **936626** |
| 33,37,41 (unconditional, N≡0,±1 mod 5) | 593527 | 0.999845026 | **890311** |
| 19,23,31 (Dirichlet GRH, N≡±2 mod 5) | 348422 | 0.993050506 | **522653** |
| 19,23,27 (Dirichlet GRH, uniform) | 352161 | 0.996821003 | **528262** |

Require log N strictly above the stated ceiling. This narrows the seven-term gap but does not close it. The earlier finite prefix is unchanged. The final arithmetic is replayed below using the previously certified quaternion-graph data, not a new rerun of that graph census.

```js
const assert=b=>{if(!b)throw Error("assert");};
const result=(function(){
const S=10n**16n, D=2n**49n;
function ceil(a,b){return a>=0n?(a+b-1n)/b:a/b;}
function floor(a,b){return -ceil(-a,b);}
const hi=(a,b)=>ceil(a*S,b),lo=(a,b)=>floor(a*S,b);
function close(a,b){
 const x=lo(a-b,a+b),y=hi(a-b,a+b); let l=x,h=y,L=0n,H=0n;
 for(let i=1n;i<=39n;i+=2n){
  L+=2n*l/i; H+=ceil(2n*h,i);
  l=l*x*x/(S*S); h=ceil(h*y*y,S*S);
 }
 // Tail on [1,2] < 2/(3^41*41*(1-1/9)) < 1/S.
 assert(18n*S<8n*41n*3n**41n);
 return [L,H+1n];
}
const [l2,h2]=close(2n,1n);
function log(a,b=1n){
 if(a<b){const [l,h]=log(b,a);return [-h,-l];}
 let j=0n; while(a>=2n*b){b*=2n;j++;}
 const [l,h]=close(a,b); return [l+j*l2,h+j*h2];
}
const H=(a,b)=>log(a,b)[1],L=(a,b)=>log(a,b)[0];

const cases=[
 ["29,33,49",[[3,3],[7,49],[11,11],[29,29]],[[5,76,104,174],[17,82,98,174]],562275976961159n,241342687714256864256n,7443n,624500n,16n],
 ["33,37,41",[[3,3],[11,11],[37,37],[41,41]],[[29,70,132,164],[53,82,132,152]],562242945414665n,227914892973020779776n,7808n,593600n,16n],
 ["19,23,31",[[19,19],[23,23],[31,31]],[[9,29,60,95]],561305660849314n,38592739836160053600n,18174n,348500n,26n],
 ["19,23,27",[[3,27],[19,19],[23,23]],[[19,34,61,81]],561471198144853n,44738015310835044384n,16342n,352200n,26n],
];

function R(h,q,W,g,e){
 const Cn=84n*e,Cd=198n*10n**7n,E=10n**7n,t=24000n;
 if(H(q,D)+ceil(g*H(5n),E)>=0n)throw Error("clock");
 if(!(5n**3n*37n**16n>50n**16n))throw Error("tail");
 const r=hi((E-g)*(t+2n)-E*t+e*(2n*t),E*(2n*t));
 const eta=lo(E*2000000n-t*e*2000000n-t*E,t*E*2000000n);
 const psi=lo((17n*5000n-293n*256n)*E-e*5000n*256n,256n*5000n*E)+lo(3n,16n*t);
 if(!(r<0n&&eta*(h+12510n)>10n*S&&psi*(h+12n)>6n*S&&h>3n*t))return S*10n;
 const b=H(W*Cd,D*Cn)+ceil(99n*g*H(5n),E)+r*h,A=H(96n*Cd,Cn);
 const terms=[
 H(2n)+b,
 b+A+hi(6873n,100n)-L(40320n)+H(836n*61n*79n,100000n*100n*1000n)+10n*H(h+12510n)-eta*h,
 b+A+hi(7118n,100n)-2n*L(24n)+H(63n,1000n)+2n*H(6084n,10000n)+9n*H(h+12510n)-eta*h,
 b+A+2901n*S+H(87n,13n)+6n*H(h+12n)-psi*h
 ];
 let s=0n;for(const x of terms){if(x>=0n)return 10n*S;let term=S,sum=S;for(let j=1n;j<=48n;j++){term=floor(term*(-x),j*S);sum+=term;}s+=ceil(S*S,sum);}
 return s;
}
return cases.map(([name,mods,reps,q,W,g,h,e])=>{
let a=72000n,b=h;while(b-a>1n){const t=(a+b)/2n;if(R(t,q,W,g,e)<S)b=t;else a=t;}
return [name,Number(b),Number(ceil(3n*b,2n)+20n),Number(ceil(1000000000n*R(b,q,W,g,e),S)),Number(ceil(1000000000n*R(b-1n,q,W,g,e),S))];
});

})();
if(result.map(x=>x[2]).join()!=="936626,890311,522653,528262")throw Error(JSON.stringify(result));
console.log(result);
```
