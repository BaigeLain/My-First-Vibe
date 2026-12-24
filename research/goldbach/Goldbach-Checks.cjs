// Node.js 18+. Run with node Goldbach-Checks.cjs
// This verifies finite identities and enclosures only.
'use strict';
const assert = require('node:assert/strict');

// x=a/b. For S_n=sum_{k=0}^n x^k/k!, tail <= term(n)*x/(n+1-x).
function signAt(a,b,n=36n) {
  let den=1n,num=1n,ap=1n;
  for(let i=1n;i<=n;i++){
    den*=i*b; ap*=a; num=num*i*b+ap;
  }
  const z=(n+1n)*b-a;
  assert(z>0n && 2n*b>a);
  const low=(2n*b-a)*num-2n*a*den;
  const high=low*z+(2n*b-a)*ap*a;
  return low>0n ? 1 : high<0n ? -1 : 0;
}
const B=10n**12n,A=1289763656667n;
assert.equal(signAt(A,B),1);
assert.equal(signAt(A+1n,B),-1);
console.log('Exact root bracket verified:',String(A)+'/'+String(B),String(A+1n)+'/'+String(B));
const t=(Number(A)+0.5)/Number(B);
const h2=(2+t-Math.exp(t))/t;
assert(h2>-0.266 && h2<-0.265);
let moments=[0,0,0],prob=Math.exp(-t);
for(let k=0;k<70;k++){
  const h=k===1?-1:k===2?h2:1;
  moments[0]+=prob*h; moments[1]+=k*prob*h; moments[2]+=k*(k-1)*prob*h;
  prob*=t/(k+1);
}
assert(Math.abs(moments[0])+Math.abs(moments[1])<2e-12);
assert(Math.abs(moments[2]-(t*t-2*t+2))<2e-12);
console.log('h(2), factorial moments at midpoint',h2,moments);

// Check exact finite differences and reconstruction with t=3 and integer scaling.
function choose(n,j){
  if(j>n)return 0n;
  let s=1n;
  for(let i=1;i<=j;i++)s=s*BigInt(n-i+1)/BigInt(i);
  return s;
}
function fact(n){let x=1n;for(let i=1;i<=n;i++)x*=BigInt(i);return x}
for(let d=1;d<=16;d++){
  const S=[];let z=0n;
  for(let j=0;j<=d;j++){
    z+=(3n**BigInt(j))*fact(d)/fact(j);S.push(z);
  }
  function square(n){
    let u=0n;
    for(let i=0;i<=d;i++)u+=(-1n)**BigInt(i)*S[d-i]*choose(n,i);
    return u*u;
  }
  const coeff=[];
  for(let j=0;j<=2*d;j++){
    let x=0n;
    for(let k=0;k<=j;k++)x+=(-1n)**BigInt(j-k)*choose(j,k)*square(k);
    assert((x<0n?-x:x)<=5n**BigInt(j)*z*z);
    coeff.push(x);
  }
  let mean=0n;
  for(let j=0;j<=2*d;j++)mean+=coeff[j]*3n**BigInt(j)*fact(2*d)/fact(j);
  assert.equal(mean,z*fact(d)*fact(2*d));
  for(let k=0;k<=3*d+3;k++){
    assert.equal(coeff.reduce((s,v,i)=>s+v*choose(k,i),0n),square(k));
  }
}
console.log('Exact Charlier identities and coefficient bounds passed for 1 <= d <= 16.');
for(const r of [10000,1000000,100000000]){
  const b=r+20*Math.sqrt(r*Math.log(r));
  assert((b-r)**2/(2*b)>=100*Math.log(r));
}
console.log('Three finite Chernoff exponent comparisons passed.');

// Finite double counting test of (20). The band below is illustrative.
const N=2**16,prime=new Uint8Array(N+1).fill(1);prime[0]=prime[1]=0;
for(let i=2;i*i<=N;i++)if(prime[i])for(let j=i*i;j<=N;j+=i)prime[j]=0;
const primes=[],band=[];
for(let i=2;i<N;i++)if(prime[i]){
  primes.push(i);
  if(i>3&&i<=67&&N%i)band.push(i);
}
const u=new Int8Array(N);
let subset=0,left=0,right=0;
for(const p of primes){
  const k=band.filter(l=>(N-p)%l===0).length;
  const member=k>0&&N-p>67;
  u[p]=member?-1:1;
  if(member){assert(!prime[N-p]);subset++}
  left+=u[p]*k*(k-1);
}
for(const a of band)for(const b of band)if(a!==b){
  for(let p=N-a*b;p>=2;p-=a*b)if(prime[p])right+=u[p];
}
assert.equal(left,right);
assert(subset>0);
console.log('Finite example without log weights:',{N,primeCount:primes.length,subset,left,right});
