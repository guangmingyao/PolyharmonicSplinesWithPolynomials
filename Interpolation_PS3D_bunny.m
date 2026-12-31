function Interpolation_PS3D_bunny()
% ni-----# of center points
% nt-----# of test points
warning off all;
% 
% f1 = @(x,y,z) .75*exp(-((9*x-2).^2+(9*y-2).^2 + (9*z-2).^2)/4);
% f2 = @(x,y,z) .75*exp(-((9*x+1).^2/49+(9*y+1).^2/10 + (9*z+1).^2/10));
% f3 = @(x,y,z) .5*exp(-((9*x-7).^2+(9*y-3).^2 +(9*z-5).^2)/4);
% f4 = @(x,y,z) .2*exp(-((9*x-4).^2+(9*y-7).^2+(9*z-5).^2));
%  f = @(x,y,z) f1(x,y,z)+f2(x,y,z)+f3(x,y,z)-f4(x,y,z);
%f = @(x,y,z) (tanh(9*(z-y-x))+1)/9;
%f = @(x,y,z) (1.25+cos(5.4*y)).*cos(6*z)./(6*(1+(3*x-1).^2));
f = @(x,y,z) exp(-81*((x-0.5).^2+(y-0.5).^2+(z-0.5).^2)/16)/3;
%f = @(x,y,z) exp(-81*((x-0.5).^2+(y-0.5).^2 + (z-0.5).^2)/4)/3;
%f = @(x,y,z) (64-81*((x-0.5).^2+(y-0.5).^2 + (z-0.5).^2)).^(0.5)./9-0.5;
%f = @(x,y,z) 1./sqrt(1+2*exp(-3*(sqrt(x.^2+y.^2+z.^2) -6.7)));
%f = @(x,y,z) exp(x+y).*cos(z)/sqrt(2);
tic
ns = 85; % number of initial local 
load('Data3D_Bunny3'); %load('Data3D_Bunny4');
bdpt=10*dsites;

load('bunny_interior_2345');
intnode=interior_pt;
nb=length(bdpt(:,1));  ni=length(intnode(:,1)); n=ni+nb; 
colpt = [intnode; bdpt];  % Define collocation points 690+1889=2579
x=colpt(:,1);y=colpt(:,2);z=colpt(:,3); 

load('bunny_interior_690');tp=testpts; ltp=length(tp);
load('Data3D_Bunny4.mat');testpts=[tp;10*dsites];
nt=length(testpts);
x2=testpts(:,1); y2=testpts(:,2); z2=testpts(:,3);
%% plot the interior points and test points---------------------------------
plot3(x,y,z,'.', testpts(:,1), testpts(:,2),testpts(:,3),'o')
legend('Interpolation', 'Evaluation')
%%
[B,nz]=localmpsmatrix2(x,y,z,x2,y2,z2,n,nt,ns);
alpha=B\f(x,y,z); clear B x y;
u=f(x2,y2,z2);  % exact solution on the test points
error = norm((alpha-u), inf);
rms = norm(alpha-u, 2) / sqrt(nt);
err = abs(alpha-u);

fprintf('ni= %5d, nt = %5d, ns= %2d, nz = %7d\n',n,nt,ns,nz);
fprintf('max abs error: %e\nRMS error: %e\n', error,rms);
toc
fprintf('=============================================================\n');

%% plot isosurface
load('Pfmat.mat')
fv = scatteredInterpolant(x2,y2,z2,alpha);
approx = fv(xe,ye,ze);
figure
isosurface(xe,ye,ze,reshape(Pf,neval,neval,neval),0,reshape(approx,neval,neval,neval));
light('Position',[0 1 1],'Style','infinite');
daspect([1 1 1]);    colorbar;  view([0,90]); title('Approximation')

%%plot interpolation error
fv = scatteredInterpolant(x2,y2,z2,err);
ev = fv(xe,ye,ze);
figure
isosurface(xe,ye,ze,reshape(Pf,neval,neval,neval),0,reshape(abs(ev),neval,neval,neval));
light('Position',[0 1 1],'Style','infinite');
daspect([1 1 1]);    colorbar;  view([0,90]); title('Absolute Errors')

%%histogram of errors
figure
histogram(err,50)
xlabel('Absolute errors');ylabel('Frequency')
set(gca,'fontsize',18)

%%plot function values
%fv = scatteredInterpolant(x2,y2,z2,u);
ef = f(xe,ye,ze);
figure
isosurface(xe,ye,ze,reshape(Pf,neval,neval,neval),0,reshape(ef,neval,neval,neval));
light('Position',[0 1 1],'Style','infinite');
daspect([1 1 1]);    colorbar;  view([0,90]); title('Exact Solution')

end
%%
function [B,i1]=localmpsmatrix2(x,y,z,x2,y2,z2,ni,nt,ns)
RBF= @(r,k) r.^(2*k-1);%PS

i1=0;  T(ni).id=[]; T2(ni).id=[];%% initiation
count=0; 

m=3;%degree of polynomials 
c=4; %degree of PS
poly_terms=(m+1)*(m+2)*(m+3)/6; 
A4=zeros(poly_terms,poly_terms);
%%
for i=1:ni
    warning('off', 'all');
    [id, ~]=knnsearch([x2 y2 z2],[x(i), y(i),z(i)], 'k',ns);
    x3=x2(id);y3=y2(id);z3=z2(id);
    ctrs=[x3 y3 z3]; %influence domain
    ns1=length(id);
    DM= DistanceMatrix(ctrs, ctrs); %Distance matrix
    d=DistanceMatrix([x(i) y(i) z(i)],ctrs); 
    
    A1=RBF(DM,c);
    
  index=0; A2 = zeros(length(x3),poly_terms);

for h=0:m
    for j=0:h
      for  k=0:h-j
        index=index+1;
        A2(:,index)= x3.^(h-j-k).*y3.^j.*z3.^k;
        A2(isnan(A2))=0;
      end
    end
end
    
    A=[A1 A2;A2' A4];  
    
    Theta=RBF(d,c); 
    
    index = 0;Aug=zeros(1,poly_terms);
    for q=0:m
        for l=0:q
            for w=0:q-l
           index=index+1;
            Aug(index) = x(i).^(q-l-w).*y(i).^l.*z(i).^w;
            
            Aug(isnan(Aug))=0;
            end
        end 
    end 
    Theta = [Theta Aug]; 
    
    coef=A\Theta';    
    T2(i).id=id;  T(i).id=coef(1:ns1); 
    count=count+length(id);
end
%%
B1=zeros(1,count);  B2=B1; B3=B1; %Reserve space for sparse matrix
for i=1:ni    %sparse matrix storage for Interior points
    ns=length(T2(i).id);
    B1(i1+1:i1+ns)=i; 
    B2(i1+1:i1+ns)=T2(i).id; 
    B3(i1+1:i1+ns)=T(i).id;
    i1=i1+ns;
end
B = sparse(B1,B2,B3,ni,nt);
return
end

function DM = DistanceMatrix(dsites,ctrs)
[M,s] = size(dsites); [N,s] = size(ctrs);
DM = zeros(M,N);
% Accumulate sum of squares of coordinate differences
% The ndgrid command produces two MxN matrices:
%   dr, consisting of N identical columns (each containing
%       the d-th coordinate of the M data sites)
%   cc, consisting of M identical rows (each containing
%       the d-th coordinate of the N centers)
for d=1:s
    [dr,cc] = ndgrid(dsites(:,d),ctrs(:,d));
    DM = DM + (dr-cc).^2;
end
DM = sqrt(DM);
end