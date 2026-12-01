const F=x=>(x*x*x-x)/6n;
for(let m=2n;m<=300n;m++){
 const s=2n**m,t=s/4n;
 const a=[7n*t,7n*t,6n*t,5n*t-1n,5n*t+1n],b=[2n*s,2n*s,s-1n,s+1n,2n];
 const sum=a=>a.reduce((r,x)=>r+F(x),0n);
 if([...a,...b].some(x=>x<2n)||sum(a)!==3n*s**3n||sum(b)!==3n*s**3n+1n)throw Error('cross-rail arithmetic');
}
console.log('Checked both five-term identities on 299 dyadic inputs.');
