// All-budget orientation: exact adaptive policy and stationary finite replay.
function topDegree(w,m){let d=0,a=w;for(let j=0;j<m;j++){if(a&1)d=j;a^=a>>1;}return d}
function verify(m){let N=1<<m,D=6n*(1n<<BigInt(2*m)),full=N-1;
 let obs=new Map();function add(l,r,w){let tr=[],a=0,b=0,ls=[],rs=[];
 function read(side){let v=(side? r>>b++ : l>>a++)&1;tr.push(side+':'+v);(side?rs:ls).push(v);}
 read(0);read(1);let equal=ls[0]===rs[0];
 while(a+b<m){
   if(ls.some(v=>v!==ls[0])||rs.some(v=>v!==rs[0]))break;
   read(equal?0:a<=b?0:1);
 }
 let key=tr.join(',');obs.set(key,(obs.get(key)||0n)+w)
 }
 // signed difference times D: the six disjoint components after cancellation.
 add(full,0,D/6n);add(0,full,-D/6n);
 for(let w=0;w<N;w++){
   let j=topDegree(w,m),num=(j?1n<<BigInt(2*(m-j)):0n)+2n; // W law denominator 4^m; j=0 iff constant
   add(w,full,num);add(w,0,-num);add(0,w,num);add(full,w,-num);
 }
 let tv=0n;for(let v of obs.values())tv+=v<0n?-v:v;
 let q=(a)=>1n<<BigInt(2*(m+1-a)); // q_a times 4^m
 let expected=D-2n*(q(m-1)+q(m>>1)+q((m+1)>>1)); // TV =1/2−sum q/6; numerator 2D·TV=D−2*(4^m)*sum q 
 if(tv!==expected)throw Error('m='+m+' got '+tv+' expected '+expected);
 let gcd=(a,b)=>b?gcd(b,a%b):a,g=gcd(tv,2n*D);
 return {m,TV:[(tv/g).toString(),(2n*D/g).toString()],leafCount:obs.size}
}
for(let m=2;m<=14;m++)console.log(verify(m))