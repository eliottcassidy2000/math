function join(A,B){let C=A|B;if(C===3||C===5||C===6)return 7;return C;}
function mask(l){return l===0?0:l===3?7:1<<(l-1);}
function fil(l,w){return {0:7,[w]:mask(l)};}
function at(X,t){let m=0;for(const a in X)if(+a>=t)m=join(m,X[a]);return m;}
function conv(X,Y){const Z={};for(const x in X)for(const y in Y){let t=+x+ +y;Z[t]=join(Z[t]??0,at(X,+x)&at(Y,+y));}return Z;}
function rank(t){return t===7?2:t===0?0:1;}
let cases=0;
for(let a=1;a<=12;a++)for(let b=a;b<=12;b++)for(let c=b;c<=12;c++){
const A=fil(1,a),B=fil(2,b),C=fil(3,c); // line 3 must use its binary bit, not the whole plane
C[c]=4;
const L=conv(conv(A,B),C),R=conv(A,conv(B,C));let d=0;
for(let t=1;t<=a+b+c;t++){const x=rank(at(L,t)),y=rank(at(R,t));
if(x!==+(b>=t)+ +(a+c>=t)||y!==+(c>=t)+ +(a+b>=t))throw Error('rank');
d+=Math.abs(x-y);}
if(d!==2*Math.min(a,c-b))throw Error('gap');cases++;}
console.log(cases);
