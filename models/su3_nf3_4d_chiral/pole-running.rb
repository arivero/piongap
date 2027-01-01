# Frozen-ray check of the renormalized two-loop pole equation.
# Standard Ruby, matrix, bigdecimal. No other PionGap computation is imported.
require 'matrix'
require 'bigdecimal/math'

# All coefficients up to the final mass-ratio logarithms are in Q(sqrt(3)).
class Quad < Numeric
  attr_reader :a,:b
  def initialize(a,b=0)
    @a,@b=a.to_r,b.to_r
  end
  def coerce(x) = [Quad.new(x), self]
  def -@ = Quad.new(-a,-b)
  def +(q)
    return Quad.new(a+q,b) unless q.is_a?(Quad)
    Quad.new(a+q.a,b+q.b)
  end
  def -(q) = self+(-q)
  def *(q)
    return Quad.new(a*q,b*q) unless q.is_a?(Quad)
    Quad.new(a*q.a+3*b*q.b,a*q.b+b*q.a)
  end
  def /(q)
    return Quad.new(a/q,b/q) unless q.is_a?(Quad)
    self*Quad.new(q.a,-q.b)/(q.a*q.a-3*q.b*q.b)
  end
  def zero? = a.zero? && b.zero?
  def to_s = b.zero? ? a.to_s : "(#{a} + #{b} sqrt(3))"
  def dec = BigDecimal(a,60)+BigDecimal(b,60)*BigMath.sqrt(BigDecimal(3),60)
end
R=Quad.new(0,1)
ID=Matrix.identity(3)
ZERO=Matrix.zero(3)
def sym(i,j,sign=1)
  Matrix.build(3) { |a,b| [a,b]==[i,j] ? 1 : ([a,b]==[j,i] ? sign : 0) }
end

# Solve a small exact system without absolute-value pivot comparisons.
def solve(rows, rhs)
  a=rows.zip(rhs).map { |r,x| r.map { |y| Quad.new(0)+y } << x }
  a.each_index do |i|
    j=(i...a.size).find { |k| !a[k][i].zero? } or raise 'singular'
    a[i],a[j]=a[j],a[i]
    pivot=a[i][i]
    a[i]=a[i].map { |x| (Quad.new(0)+x)/pivot }
    a.each_index do |k|
      next if k==i
      v=a[k][i]
      a[k]=a[k].zip(a[i]).map { |x,y| x-y*v }
    end
  end
  a.map(&:last)
end

# Inverse pole M - p K on a real octet direction A.
def q2(a,x,p) = (x*a*a).trace-p*(a*a).trace/2r
G4=[1r/8,3r/8,11r/144,0,5r/48] # L4 to L8 beta coefficients
def q4(a,x,p,local)
  l4,l5,l6,l7,l8=local
  m=(x*a*a).trace
  b=(x*a).trace
  32*l6*x.trace*m+32*l7*b*b+16*l8*(x*a*x*a+x*x*a*a).trace-
    p*(8*l4*x.trace*(a*a).trace+8*l5*m)
end
def polar(a,b,&block) = (block.call(a+b)-block.call(a-b))/4r

# Distinct labelled waves A(+k), A(-k), B(+l), B(-l).
# Extract the multilinear coefficient with a subset convolution. The
# coefficient of U on a subset is i^size times the symmetrized product.
SUB=(0..15).map { |m| (0..m).select { |j| j&m==j } }
POP=(0..15).map { |m| m.digits(2).sum }
PERMS=(0..3).to_a.permutation.to_a
def vertex(a,b,x,p,q,order)
  fields=[a,a,b,b]
  u=[ID]
  (1..15).each do |m|
    terms=4.times.select { |j| m[j]==1 }.map { |j| fields[j]*u[m^(1<<j)] }
    u << terms.reduce(:+)*(1r/POP[m])
  end
  chi=x*2
  # Pair derivatives. A single mixed k.l averages to zero.
  kin=lambda do |m|
    SUB[m].reduce(ZERO) do |out,j|
      l=m^j
      dot=(j[0]-j[1])*(l[0]-l[1])*p+(j[2]-j[3])*(l[2]-l[3])*q
      dot.zero? ? out : out-u[j]*u[l]*(dot*(-1)**POP[j])
    end
  end
  plus=lambda { |m| chi*u[m]+u[m]*chi*((-1)**POP[m]) }
  return (kin.call(15)+plus.call(15)).trace/4r if order==2
  # For L1,L2 a crossed contraction averages to (k^2 l^2)/4.
  dot4=lambda { |i,j| i/2==j/2 ? p*q : p*q/4r }
  ans=PERMS.sum do |i,j,l,h|
    (fields[i]*fields[j]).trace*(fields[l]*fields[h]).trace*
      (3r/32*dot4.call(i,j)+3r/16*dot4.call(i,l))
  end
  SUB[15].each do |m|
    l=15^m
    d=kin.call(m)
    c=plus.call(l)
    ans+=d.trace*c.trace/8r+3r/8*(d*c).trace+
         11r/144*plus.call(m).trace*c.trace+5r/24*(chi*u[m]*chi*u[l]).trace
  end
  ans
end

# First derivative of a polynomial of degree at most six. Only L2 is
# differentiated and it is of degree at most five in the displacement.
def derivative(&fn)
  [3r/4,-3r/20,1r/60].each_with_index.sum do |w,j|
    w*(fn.call(j+1)-fn.call(-1-j))
  end
end
def proj(v) = v[4]-11r/4*v[3]
def xpart(v) = Matrix.diagonal(*v[0..2])
def ppart(v) = [0,0,v[3],0,v[4]]

# BCE SU(3) double poles, in the order O12..21, O31..33.
G6=[19r/64,67r/192,-29r/288,5r/72,73r/576,25r/576,-31r/576,
    11r/1944,13r/1296,59r/3888,1025r/2592,569r/2592,-31r/81]

# Tree Hessians. For a neutral eigenvector replace p A by m(A).
def sixth(a,x)
  b=(x*a).trace
  ma=x*a+a*x-ID*(2r/3*b)
  c=x*4
  h=(x*a*a+a*a*x)*(-1r/2)-a*x*a
  f=(a*x+x*a)*2  # chi_- = -i f times the field
  [(c*ma*ma).trace*4,c.trace*(ma*ma).trace*4,(a*ma*c*c).trace,
   (a*ma*c).trace*c.trace,(a*ma).trace*(c*c).trace,(c*a*c*ma).trace,
   (a*c).trace*(ma*c).trace,3*(c*c*h).trace,
   2*(c*h).trace*c.trace+(c*c).trace*h.trace,3*c.trace*c.trace*h.trace,
   -(f*f*c).trace,-c.trace*(f*f).trace,-(c*f).trace*f.trace].map { |v| -2*v }
end
def evaluate(delta, gl=G4, tree_only=false)
  x=Matrix.diagonal(-1+delta/2r,8-4*R+delta/2r,8+4*R+delta/2r)
  p=[7-4*R+delta,7+4*R+delta,16+delta,delta,20+delta]
  pairs=[[0,1],[0,2],[1,2]]
  axes=pairs.map { |i,j| sym(i,j) } +
       [Matrix.diagonal(-4,2+R,2-R), Matrix.diagonal(2,2*R-1,-1-2*R)]
  dirs=Matrix.identity(5).to_a
  jac=axes.each_with_index.map do |a,i|
    dirs.map { |d| q2(a,xpart(d),ppart(d)[i]) }
  end
  # Retune all three inputs, solving also for the other two poles.
  v=solve(jac,axes.each_with_index.map { |a,i| -q4(a,x,p[i],gl) })
  dx,dp=xpart(v),ppart(v)
  raise 'linear projection' unless proj(v).zero?
  # Off-diagonal mixed pole from the two-dimensional determinant.
  insert=lambda { |a,i| q2(a,dx,dp[i])+q4(a,x,p[i],gl) }
  da=axes.each_with_index.map do |a,i|
    next ZERO if i<3
    b=axes[7-i]
    b*(-polar(a,b){|c| insert.call(c,i)}/q2(b,x,p[i]))
  end
  slope=lambda do |a,i,d,m|
    (q4(a,x+d,p[i]+m,gl)-q4(a,x-d,p[i]-m,gl))/2r
  end
  v2=solve(jac,axes.each_with_index.map do |a,i|
    -slope.call(a,i,dx,dp[i])-polar(a,da[i]){|c| insert.call(c,i)}
  end)
  p44=proj(v2)
  return p44 if tree_only
  raise 'loop direction' unless gl==G4
  p6=13.times.map do |j|
    proj(solve(jac,axes.map { |a| -sixth(a,x)[j] }))
  end
  local=p6.zip(G6).sum { |c,g| c*g }
  double=(p44-local)/4r
  puts "shift #{delta}   P44 #{p44}   P6 #{local}   double #{double}"
  puts "BCE sensitivity #{p6.join(' ')}"
  dj=axes.each_with_index.map do |a,i|
    dirs.map do |d|
      x1,p1=xpart(d),ppart(d)[i]
      slope.call(a,i,x1,p1)+2*polar(a,da[i]) { |c| q2(c,x1,p1) }
    end
  end
  extra=0
  finite=BigDecimal(0)
  dp_terms=5.times.map do |j|
    rhs=Array.new(5,0)
    drhs=Array.new(5,0)
    internal=[axes[j]]
    internal << sym(*pairs[j],-1) if j<3
    internal.each do |b|
      norm=(b*b).trace/2r
      dn=x.trace*2*norm+3*(x*b*b).trace
      axes.each_with_index do |a,i|
        tree=lambda do |s|
          vertex(a+da[i]*s,b+da[j]*s,x+dx*s,p[i]+dp[i]*s,p[j]+dp[j]*s,2)
        end
        l=tree.call(0)
        dl=derivative(&tree)+vertex(a,b,x,p[i],p[j],4)
        rhs[i]+=p[j]*l/(2*norm)
        drhs[i]+=((dp[j]-p[j]*dn/norm)*l+p[j]*dl)/(2*norm)
      end
    end
    u=solve(jac,rhs)
    du=solve(jac,drhs.each_with_index.map{|z,i| z-dj[i].zip(u).sum{|c,y| c*y}})
    base,weight=proj(u),proj(du)
    extra+=base*dp[j]/p[j]
    finite+=weight.dec*BigMath.log((Quad.new(0)+p[j]).dec,55)
    puts "  #{j+1}  H0 #{base}   H1 #{weight}"
    weight
  end
  puts "derivative of logarithms #{extra}   sum H1 #{dp_terms.sum}"
  raise 'RG consistency' unless (dp_terms.sum+4*double).zero?
  [double,finite+extra.dec,p6,extra]
end
# Homogeneous quadratic dependence: compare all pure and mixed terms.
basis=Matrix.identity(5).to_a
checks=basis+basis.combination(2).map{|a,b| a.zip(b).map{|u,v| u+v}}
checks.each do |g|
  raise 'tree product' unless (evaluate(3,g,true)-evaluate(4,g,true)).zero?
end
puts 'All 15 local products agree between shifts'
a,b=evaluate(3),evaluate(4)
raise 'order-six sensitivity' unless a[2].zip(b[2]).all?{|u,v| (u-v).zero?}
raise 'log argument derivative' unless (a[3]-b[3]).zero?
puts "single difference #{((b[1]-a[1])/2).round(30).to_s('F')}"
