# The shortest even-root cooling square rivals occupy exactly two Pell phases

In [Littlewood’s even-root second-cooling family](https://github.com/eliottcassidy2000/math/blob/b416b4af30f3a07fcce50a0b5d74e808e5d55b1c/research/littlewood-collatz-first-live-cooling-square-and-pell-veto.md), length nine is sharp for a smaller square rival, as independently found in [Littlewood's shortest-arm audit](https://github.com/eliottcassidy2000/math/blob/a06f032f164d0701a114ed57ad8620af8ea79cf3/research/littlewood-collatz-even-root-shortest-square-rival-nine.md). The exact classification sharpens existence: **all** these shortest-arm joins belong to two Pell rays, with admissible exponents **9 and 39 modulo 48** respectively. Their count with larger seed at most B is log(B)/(48 log(59+2√870))+O(1).

Take positive even q≡±50 mod 145, u=(4q²+5)/145, seed n=16u−1, landing y=(81u−1)/4. The first raw mark is n+y=q², at step six and before any drop. The unique nine-step reverse word 101111101 (1 odd, 0 even) gives height m²=(128u−45)/27, automatically smaller if integral and positive. The norm equation is X²−870Y²=11770 with X=32q,Y=3m.

Let ε=59+2√870. Reduce X+Y√870>0 into [√(11770/ε),√(11770ε)) by multiplying by powers of ε. This bounds |Y| by √(118·11770/870); an exact square check leaves only 140±3√870. Traverse the unit map mod 27840 on each. Both cycles have length 1392, and the tests X≡1600 or 7680 mod 9280, Y≡3 mod 6 select 29 marks each: j≡9 mod 48 on the minus ray and j≡39 mod 48 on the plus ray. Positivity gives precisely j=9+48t or 39+48t for t≥0. The reduced representatives make the rays disjoint, and n grows as a constant times ε^(2j) on each, giving the count.

One witness has q=3567728270920960790 and m=1290211376718763981. Its larger seed is 5618178213574033034124021131792518223 and its landing is 7110506801554635558813214244924905877. The rival arrives on an odd step and the main orbit by halving. This does not assert two square starts or universal descent.

## Independent short-word exclusion

A shortest square arm starts at an odd square: an even square can be divided by 4 to remove two initial forward steps; an even one-hop source cannot give a fresh odd arrival. Thus the inverse word starts and ends in 1. The one-letter source is 3 mod 8. At length L≥2 with s odd inverses the source is (a u−b)/3^s, a=81·2^(L−2). The replay retains possible smaller sources using u≥69, including equal slopes. With f=1 or 2 according as L is even or odd, K=f·18·2^floor((L−2)/2), J=3^floor(s/2), the square conditions force X²−145f3^(s mod 2)Y²=f(145b−5a), X=Kq,Y=Jm. A final integer source forces every earlier inverse value to be an integer: a reduced odd denominator, once present, survives both inverse maps. At an integral odd inverse the result is odd, so forward parity is correct. The replay checks all reduced norm representatives and their complete synchronized modular unit cycles. Through length 9 no word other than 101111101 survives.

```js
function isqrt(n){if(n<0n)return -1n;if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
function unit(D){const a0=isqrt(D);if(a0*a0===D)return null;let m=0n,d=1n,a=a0,x0=0n,x=1n,y0=1n,y=0n;for(let k=1;k<=10000;k++){[x0,x]=[x,x*a+x0];[y0,y]=[y,y*a+y0];if(x*x-D*y*y===1n)return[x,y,k];m=d*a-m;d=(D-m*m)/d;a=(a0+m)/d;}return null;}
const abs=x=>x<0n?-x:x;
const mod=(x,m)=>(x%m+m)%m;
const gcd=(x,y)=>y?gcd(y,x%y):x;
function candidates(row){
 const [word,aa,bb,s]=row,L=word.length,A=BigInt(aa),B=BigInt(bb),f=L%2?2n:1n,K=f*18n*2n**BigInt(Math.floor((L-2)/2)),J=3n**BigInt(Math.floor(s/2));
 const D=145n*f*(s%2?3n:1n),C=f*(145n*B-5n*A),[a,b]=unit(D);
 if(!C)throw Error('zero norm');
 const cap=isqrt(2n*a*abs(C)/D)+1n, mx=290n*K,my=2n*J,M=mx/gcd(mx,my)*my;
 let hits=[],rep=0;
 for(let Y=-cap;Y<=cap;Y++){
  const d=C+D*Y*Y,X0=isqrt(d);
  if(X0<0n||X0*X0!==d)continue;
  for(const X of X0?[X0,-X0]:[0n]){
   if(X<0n&&Y<=0n||X<=0n&&Y<0n)continue;
   if(X>=0n&&Y<0n&&X*X<=D*Y*Y||X<0n&&Y>=0n&&X*X>=D*Y*Y)continue;
   rep++;
   let x=mod(X,M),y=mod(Y,M),i=0;const x0=x,y0=y;
   do {
     if((x%mx===50n*K||x%mx===240n*K)&&y%my===J){hits.push([String(X),String(Y),i]);break;}
     [x,y]=[mod(a*x+D*b*y,M),mod(b*x+a*y,M)];i++;
   }while(x!==x0||y!==y0);
  }
 }
 return{word,D:String(D),C:String(C),rep,hits};
}
function tapeScan(H){let row=[[81n,1n,4n,'',0]],ret=[];for(let l=1;l<=H;l++){const next=[],checks=[];
 for(const [A,B,D,w,h] of row)for(let b=l===1?1:0;b<2;b++){
  const a=2n*A,c=2n*B+(b?D:0n),d=D*(b?3n:1n),z=w+b,s=h+b;
  next.push([a,c,d,z,s]);if(l<2||!b)continue;
  if((a>16n*d&&(a-16n*d)*69n>=c-d)||(a===16n*d&&c<=d))continue;
  if(l>=5&&mod(-c/4n,8n)!==d/4n%8n)continue;
  checks.push(candidates([z,String(a/4n),String(c/4n),s]));
 }
 ret.push([l,checks.length,checks.filter(q=>q.hits.length)]);row=next;
 }return ret;
}
const out=tapeScan(9);
if(out.slice(0,8).some(x=>x[2].length)||String(out[8][2].map(x=>x.word))!=='101111101')throw Error('length');
const D=870n,C=11770n,M=27840n;
const step=(x,y)=>[59n*x+1740n*y,2n*x+59n*y];
let reps=0;
for(let t=-isqrt(118n*C/D)-1n;t<=isqrt(118n*C/D)+1n;t++){
 const x0=isqrt(C+D*t*t);if(x0*x0!==C+D*t*t)continue;
 if(x0!==140n||abs(t)!==3n)throw Error('representative');
 let x=x0,y=mod(t,M),i=0,h=[];
 do{if((x%9280n===1600n||x%9280n===7680n)&&y%6n===3n)h.push(i);[x,y]=step(x,y).map(z=>mod(z,M));i++;}while(x!==x0||y!==mod(t,M));
 if(i!==1392||h.length!==29||h.some((j,v)=>j!==(t<0n?9:39)+48*v))throw Error('clock');
 reps++;
}
if(reps!==2)throw Error('orbit count');
let X=140n,Y=-3n;for(let i=0;i<9;i++)[X,Y]=step(X,Y);
const q=X/32n,m=Y/3n,u=(4n*q*q+5n)/145n,n=16n*u-1n,y=(81n*u-1n)/4n;
if(![50n,240n].includes(q%290n)||m%2n!==1n||q*32n!==X||m*3n!==Y||m*m>=n||n+y!==q*q)throw Error('marks');
const T=z=>z%2n?(3n*z+1n)/2n:z/2n;
let z=m*m,w=n,word='';for(let i=0;i<9;i++){word=(z%2n)+word;z=T(z);}
for(let i=0;i<6;i++){w=T(w);if(w<n)throw Error('earlier drop');}
if(w!==y||z!==y||word!=='101111101')throw Error('meeting');
```
