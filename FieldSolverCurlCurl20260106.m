%% FieldSolver in the Theta-Pinch

clear
clc
close all


% constant
c = 3e8;
mu0 = 4*pi*1e-7;
epsilon = c^2/mu0;

% global Nr Nz zstart zend rstart rend dr dz dt t r z

% 网格数
higth = 2
width = 8
% 格点数
Nz = higth + 1
Nr = width + 1
% 格点序号
zstart = 1; 
zend = Nz; 
rstart = 1;
rend = Nr;
% 网格尺寸
dz = 0.01;
dr = dz;
% 时间间隔
dt = 1e-9;
t = (1:10000)*dt;
% 格点真实坐标
r = (0:Nr-1)*dr;
z = (0:Nz-1)*dz;
[gridz, gridr] = meshgrid(z, r);






%% 初始化

E1 = zeros(Nz,Nr);
E2 = zeros(Nz,Nr);
E3 = zeros(Nz,Nr);

Br = zeros(Nz,Nr);
Bz = zeros(Nz,Nr);
Bt = zeros(Nz,Nr);

Jr = zeros(Nz,Nr);
Jz = zeros(Nz,Nr);
Jt = zeros(Nz,Nr);

CurlE = {zeros(Nz,Nr),zeros(Nz,Nr),zeros(Nz,Nr)};
CurlB = {zeros(Nz,Nr),zeros(Nz,Nr),zeros(Nz,Nr)};



%% 散度的梯度,由于矢量有三个方向，且在该计算中相互耦合，因此列相量E需要三个方向一起计算，index变换扩大3倍，二维矩阵体量提升9倍
% 本程序主要是求线性方程组 CurlCurl X E = S 中的E数列，E数列由E1,E2,E3由矩阵降维到数列构成
CurlCurl = zeros(3*Nr*Nz,3*Nr*Nz);
E = zeros(3*Nr*Nz,1);
S = zeros(3*Nr*Nz,1);

mu = cell(Nz, Nr);%这里用cell定义mu多层矩阵，在fortran是三维矩阵，最后一维为1~9，与这里一个cell里的九个元素对应

% 若将mu设为0，其实就是将散度梯度项置零
for i=1:Nr
    for j=1:Nz
        mu{j,i} = [0,0,0;...
                   0,0,0;...
                   0,0,0];
    end
end

%% 解析方法，主要用于和数值方法进行对比

%dt间电流上升速值
dj = 0;
%外部源项坐标序号
Nc = 2;

% 
% %无限长螺线管
% Et1 = -(0:Nc-1)*dr*mu0*dr*dj/dt/2*1;%无限长螺线管以内
% Bz1 = mu0*dr*dj;%无限长螺线管以内
% if Nc < Nr
%     Et1(Nc+1:Nr) = (Nc-1)./(Nc:Nr-1).*Et1(Nc-1);%无限长螺线管以外
% end

%圆柱侧壁轴向电流
if Nc == 1
    Ez1(1) = 0;
    Ez1(2:Nr) = 1/16*mu0*dr*dr*dj/dt*(1+2*log(2*(1:Nr-1)/1));
%     Bz1 = 2*pi*(Nc-1)*dr*mu0*dr*dj/(2*pi*(Nc-1)*dr);%无限长圆柱侧壁电流以外
else
    %r<rc
    Ez1(1:Nc-1) = 0;
    %r>rc
    Ez1(Nc:Nr) = 1/2*mu0*((Nc-1+1/2)^2-(Nc-1-1/2)^2)*dr*dr*dj/dt*(log((Nc-1:Nr-1)*dr)-log((Nc-1)*dr));%无限长圆柱侧壁电流以外
    Bz1 = 2*pi*(Nc-1)*dr*mu0*dr*dj/(2*pi*(Nc-1)*dr);%无限长圆柱侧壁电流以外
end


%% 外边界（r=rend）条件 移至下一节
% for j = 1 : zend
% 
%     index = (j-1)*Nr + rend;
%     b_index1 = 3*(index-1) + 1;%r方向
%     b_index2 = b_index1 + 1; %z方向
%     b_index3 = b_index1 + 2; %t方向
% %     BdyMtrx(j,index) = 1; 
% %     BdyBz(j) = 1;
%     CurlCurl(b_index1,b_index1) = -1; %子矩阵为单位对角矩阵
%     CurlCurl(b_index2,b_index2) = -1; %后面对CurCurl取负号，但对于边界条件为系数为1，因此这里提前反号
%     CurlCurl(b_index3,b_index3) = -1; %后面对CurCurl取负号，但对于边界条件为系数为1，因此这里提前反号 
% %     S(b_index1) = 0;
% %     S(b_index2) = 0;
% %     S(b_index3) = 0;
% 
% % %无限长螺线管边界，验证轴向电场
% %     S(b_index1) = 0;
% %     S(b_index2) = 0;
% %     S(b_index3) = Et1(rend);
% 
% % 圆柱外壁Nr处的源项（由解析解获得），验证轴向电场
%     S(b_index1) = 0;
%     S(b_index2) = Ez1(rend);
%     S(b_index3) = 0;
% 
% end

% %% 尝试不采用Ez(r=rend)作为边界条件，改为将Ez(r=Nc)置为0，这里需要将对应S(rend)的行换成对应S(Nc)的行。
% 
% for j = 1 : zend
% 
%     index = (j-1)*Nr + rend;
%     b_index1 = 3*(index-1) + 1;%r方向
%     b_index2 = b_index1 + 1; %z方向
%     b_index3 = b_index1 + 2; %t方向
% 
%     Nc_index = (j-1)*Nr + 1;
%     Nc_index1 = 3*(Nc_index-1) + 1;%r方向
%     Nc_index2 = Nc_index1 + 1; %z方向
%     Nc_index3 = Nc_index1 + 2; %t方向
% 
%     CurlCurl(b_index1,Nc_index1) = 1; %子矩阵为单位对角矩阵
%     CurlCurl(b_index2,Nc_index2) = 1;
%     CurlCurl(b_index3,b_index3) = 1;
%     S(b_index1) = 0;
%     S(b_index2) = 0;
%     S(b_index3) = 0;
% 
% % %无限长螺线管边界，验证轴向电场
% %     S(b_index1) = 0;
% %     S(b_index2) = 0;
% %     S(b_index3) = Et1(rend);
% 
% %圆柱外壁Nr处的源项（由解析解获得），验证轴向电场
%     S(b_index1) = 0;
%     S(b_index2) = 0;
%     S(b_index3) = 0;
% 
% 
% 
% end
    

%% 系数矩阵

% 针对每个空间点‘b’建立与之相关的系数矩阵
for i = 1 : rend
    
    for j = 1 : zend
        
        %9格点的名称
        %  g   e   i
        %  a   b   c
        %  f   d   h

        % 空间中b点周围的格点序号
        jd = j-1;%下方
        ju = j+1;%上方
        il = i-1;%左方
        ir = i+1;%左方
        
        % 在E和S数列中的序号初值（未展开为3个方向）
%         index = (j-1)*Nr + i; %就是b点的序号初值
        b_index = (j-1)*Nr + i;

        a_index = (j-1)*Nr + il;%左
        c_index = (j-1)*Nr + ir;%右
        d_index = (jd-1)*Nr + i;%下
        e_index = (ju-1)*Nr + i;%上
        f_index = (jd-1)*Nr + il;%左下
        g_index = (ju-1)*Nr + il;%左上
        h_index = (jd-1)*Nr + ir;%右下
        i_index = (ju-1)*Nr + ir;%右上

        % 在E和S数列中的序号（展开为3个方向）       
        a_index1 = 3*(a_index-1) + 1;%r方向
        a_index2 = a_index1 + 1; %z方向
        a_index3 = a_index1 + 2; %t方向
        
        b_index1 = 3*(b_index-1) + 1;%r方向
        b_index2 = b_index1 + 1; %z方向
        b_index3 = b_index1 + 2; %t方向
        
        c_index1 = 3*(c_index-1) + 1;%r方向
        c_index2 = c_index1 + 1; %z方向
        c_index3 = c_index1 + 2; %t方向
        
        d_index1 = 3*(d_index-1) + 1;%r方向
        d_index2 = d_index1 + 1; %z方向
        d_index3 = d_index1 + 2; %t方向
        
        e_index1 = 3*(e_index-1) + 1;%r方向
        e_index2 = e_index1 + 1; %z方向
        e_index3 = e_index1 + 2; %t方向
        
        f_index1 = 3*(f_index-1) + 1;%r方向
        f_index2 = f_index1 + 1; %z方向
        f_index3 = f_index1 + 2; %t方向
        
        g_index1 = 3*(g_index-1) + 1;%r方向
        g_index2 = g_index1 + 1; %z方向
        g_index3 = g_index1 + 2; %t方向
        
        h_index1 = 3*(h_index-1) + 1;%r方向
        h_index2 = h_index1 + 1; %z方向
        h_index3 = h_index1 + 2; %t方向
        
        i_index1 = 3*(i_index-1) + 1;%r方向
        i_index2 = i_index1 + 1; %z方向
        i_index3 = i_index1 + 2; %t方向
        
        
        
        if j==1 %轴向边界条件采用周期性边界条件
            %jd小于1（f,d,h），根据周期性边界条件将其影响计入j=zend的点的系数
            jd = Nz-1;
%             %jd小于1（f,d,h），根据对称性边界条件将其影响计入j=zend的点的系数
%             jd = Nz;
            d_index = (jd-1)*Nr + i;%下
            d_index1 = 3*(d_index-1) + 1;%r方向
            d_index2 = d_index1 + 1; %z方向
            d_index3 = d_index1 + 2; %t方向
            f_index = (jd-1)*Nr + il;%左下
            f_index1 = 3*(f_index-1) + 1;%r方向
            f_index2 = f_index1 + 1; %z方向
            f_index3 = f_index1 + 2; %t方向
            h_index = (jd-1)*Nr + ir;%右下
            h_index1 = 3*(h_index-1) + 1;%r方向
            h_index2 = h_index1 + 1; %z方向
            h_index3 = h_index1 + 2; %t方向            
            
        elseif j==zend
            %ju大于zend'（g,e,i），根据周期性边界条件将其影响计入j=1的点的系数
            ju = 1+1;
%             %ju大于zend'（g,e,i），根据对称性边界条件将其影响计入j=1的点的系数
%             ju = 1;
            e_index = (ju-1)*Nr + i;%上
            e_index1 = 3*(e_index-1) + 1;%r方向
            e_index2 = e_index1 + 1; %z方向
            e_index3 = e_index1 + 2; %t方向
            g_index = (ju-1)*Nr + il;%左上
            g_index1 = 3*(g_index-1) + 1;%r方向
            g_index2 = g_index1 + 1; %z方向
            g_index3 = g_index1 + 2; %t方向        
            i_index = (ju-1)*Nr + ir;%右上
            i_index1 = 3*(i_index-1) + 1;%r方向
            i_index2 = i_index1 + 1; %z方向
            i_index3 = i_index1 + 2; %t方向
        end
        
        %% 系数矩阵计算
        if i == rend %外边界
%             %定斜边界条件
%             %r方向的系数，在CurlCurl中是第index1行的系数
%             %先计算Laplace那部分,index1为CurlCurl第index1行，与E数列相乘后等于S数列第index1行，为（j，i）点处r方向的源
%             %c点取消，保留一半的b
% %             CurlCurl(b_index1,c_index1) = (i-1+1/2+1/2)/(i-1+1/2)/dr^2;%与E1相乘的项%
%             CurlCurl(b_index1,a_index1) = (i-1+1/2-1/2)/(i-1+1/2)/dr^2;            
%             CurlCurl(b_index1,e_index1) = 1/dz^2;
%             CurlCurl(b_index1,d_index1) = 1/dz^2;
%             CurlCurl(b_index1,b_index1) = -(1/dr^2 + CurlCurl(b_index1, d_index1) + CurlCurl(b_index1, e_index1))-1/((i-1+1/2)*dr)^2;%中
%             %再加上散度的梯度那部分
%             %c点取消，保留一半的b
%             %h，i点取消，恢复d和e
% %             CurlCurl(b_index1,c_index1) = CurlCurl(b_index1,c_index1) + mu{j,ir}(1,1)*2*(ir+1/2-1)/(ir+1/2-1+i+1/2-1)/dr^2;%与E1相乘的项，右
% %             CurlCurl(b_index1,c_index2) = mu{j,ir}(1,2)*2*(ir-1)/(ir-1+i-1)/dr^2;%与E2相乘的项
% %             CurlCurl(b_index1,c_index3) = mu{j,ir}(1,3)*2*(ir-1)/(ir-1+i-1)/dr^2;%与E3相乘的项
%             CurlCurl(b_index1,a_index1) = CurlCurl(b_index1,a_index1) + mu{j,il}(1,1)*2*(il+1/2-1)/(il+1/2-1+i+1/2-1)/dr^2;%与E1相乘的项，左
%             CurlCurl(b_index1,a_index2) = mu{j,il}(1,2)*2*(il-1)/(il-1+i-1)/dr^2;%与E2相乘的项
%             CurlCurl(b_index1,a_index3) = mu{j,il}(1,3)*2*(il-1)/(il-1+i-1)/dr^2;%与E3相乘的项
%             CurlCurl(b_index1,b_index1) = CurlCurl(b_index1,b_index1) - mu{j,i}(1,1)*1*((i+1/2-1)/(ir+1/2-1+i+1/2-1)+(i+1/2-1)/(il+1/2-1+i+1/2-1))/dr^2;%与E1相乘的项，中
%             CurlCurl(b_index1,b_index2) = -mu{j,i}(1,2)*1*((i-1)/(ir-1+i-1)+(i-1)/(il-1+i-1))/dr^2;%与E2相乘的项
%             CurlCurl(b_index1,b_index3) = -mu{j,i}(1,3)*1*((i-1)/(ir-1+i-1)+(i-1)/(il-1+i-1))/dr^2;%与E3相乘的项
%             CurlCurl(b_index1,f_index1) = mu{jd,il}(2,1)*1/4/dr/dz;%左下角,与E1相乘的项
%             CurlCurl(b_index1,f_index2) = mu{jd,il}(2,2)*1/4/dr/dz;
%             CurlCurl(b_index1,f_index3) = mu{jd,il}(2,3)*1/4/dr/dz;
% %             CurlCurl(b_index1,i_index1) = mu{ju,ir}(2,1)*1/4/dr/dz;%右上角,与E1相乘的项
% %             CurlCurl(b_index1,i_index2) = mu{ju,ir}(2,2)*1/4/dr/dz;
% %             CurlCurl(b_index1,i_index3) = mu{ju,ir}(2,3)*1/4/dr/dz;
%             CurlCurl(b_index1,e_index1) = CurlCurl(b_index1,e_index1) + mu{ju,i}(2,1)*1/4/dr/dz;%右上角,与E1相乘的项
%             CurlCurl(b_index1,e_index2) = CurlCurl(b_index1,e_index2) + mu{ju,i}(2,2)*1/4/dr/dz;
%             CurlCurl(b_index1,e_index3) = CurlCurl(b_index1,e_index3) +mu{ju,i}(2,3)*1/4/dr/dz;
%             CurlCurl(b_index1,g_index1) = -mu{ju,il}(2,1)*1/4/dr/dz;%左上角,与E1相乘的项
%             CurlCurl(b_index1,g_index2) = -mu{ju,il}(2,2)*1/4/dr/dz;
%             CurlCurl(b_index1,g_index3) = -mu{ju,il}(2,3)*1/4/dr/dz;
% %             CurlCurl(b_index1,h_index1) = -mu{jd,ir}(2,1)*1/4/dr/dz;%右下角,与E1相乘的项
% %             CurlCurl(b_index1,h_index2) = -mu{jd,ir}(2,2)*1/4/dr/dz;
% %             CurlCurl(b_index1,h_index3) = -mu{jd,ir}(2,3)*1/4/dr/dz;
%             CurlCurl(b_index1,d_index1) = CurlCurl(b_index1,d_index1) -mu{jd,i}(2,1)*1/4/dr/dz;%右下角,与E1相乘的项
%             CurlCurl(b_index1,d_index2) = CurlCurl(b_index1,d_index2) -mu{jd,i}(2,2)*1/4/dr/dz;
%             CurlCurl(b_index1,d_index3) = CurlCurl(b_index1,d_index2) -mu{jd,i}(2,3)*1/4/dr/dz;
%             
%             
%             
%             
%             %z方向的系数，行为index2的系数
%             %先计算Laplace那部分,index2为CurlCurl第index2行，与E数列相乘后等于S数列第index2行，为（j，i）点处z方向的源
%             %c点取消，保留一半的b
% %             CurlCurl(b_index2,c_index2) = (i-1+1/2)/(i-1)/dr^2;
%             CurlCurl(b_index2,a_index2) = (i-1-1/2)/(i-1)/dr^2;
%             CurlCurl(b_index2,e_index2) = 1/dz^2;
%             CurlCurl(b_index2,d_index2) = 1/dz^2;
%             CurlCurl(b_index2,b_index2) = -(1/dr^2 + CurlCurl(b_index2, d_index2) + CurlCurl(b_index2, e_index2));
%             %再加上散度的梯度那部分
%             %没有c点
%             %h，i点取消，恢复d和e
%             CurlCurl(b_index2,e_index1) = mu{ju,i}(2,1)/dz^2;%与E1相乘的项,上
%             CurlCurl(b_index2,e_index2) = CurlCurl(b_index2,e_index2) + mu{ju,i}(2,2)/dz^2;%与E2相乘的项
%             CurlCurl(b_index2,e_index3) = mu{ju,i}(2,3)/dz^2;%与E3相乘的项
%             CurlCurl(b_index2,d_index1) = mu{jd,i}(2,1)/dz^2;%与E1相乘的项，下
%             CurlCurl(b_index2,d_index2) = CurlCurl(b_index2,d_index2) + mu{jd,i}(2,2)/dz^2;%与E2相乘的项
%             CurlCurl(b_index2,d_index3) = mu{jd,i}(2,3)/dz^2;%与E3相乘的项
%             CurlCurl(b_index2,b_index1) = -mu{j,i}(2,1)*2/dz^2;%与E1相乘的项,中
%             CurlCurl(b_index2,b_index2) = CurlCurl(b_index2,b_index2) - mu{j,i}(2,2)*2/dz^2;
%             CurlCurl(b_index2,b_index3) = -mu{j,i}(2,3)*2/dz^2;
%             CurlCurl(b_index2,f_index1) = mu{jd,il}(1,1)*(il+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,左下角
%             CurlCurl(b_index2,f_index2) = mu{jd,il}(1,2)*(il-1)/(i-1)/4/dr/dz;%左下角
%             CurlCurl(b_index2,f_index3) = mu{jd,il}(1,3)*(il-1)/(i-1)/4/dr/dz;%左下角
% %             CurlCurl(b_index2,i_index1) = mu{ju,ir}(1,1)*(ir+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右上角
% %             CurlCurl(b_index2,i_index2) = mu{ju,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz;
% %             CurlCurl(b_index2,i_index3) = mu{ju,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz;
%             CurlCurl(b_index2,e_index1) = CurlCurl(b_index2,e_index1) + mu{ju,i}(1,1)*(i+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右上角
%             CurlCurl(b_index2,e_index2) = CurlCurl(b_index2,e_index2) + mu{ju,i}(1,2)*(i-1)/(i-1)/4/dr/dz;
%             CurlCurl(b_index2,e_index3) = CurlCurl(b_index2,e_index3) + mu{ju,i}(1,3)*(i-1)/(i-1)/4/dr/dz;
%             CurlCurl(b_index2,g_index1) = -mu{ju,il}(1,1)*(il+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,左上角
%             CurlCurl(b_index2,g_index2) = -mu{ju,il}(1,2)*(il-1)/(i-1)/4/dr/dz;
%             CurlCurl(b_index2,g_index3) = -mu{ju,il}(1,3)*(il-1)/(i-1)/4/dr/dz;
% %             CurlCurl(b_index2,h_index1) = -mu{jd,ir}(1,1)*(ir+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右下角
% %             CurlCurl(b_index2,h_index2) = -mu{jd,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz;
% %             CurlCurl(b_index2,h_index3) = -mu{jd,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz;   
%             CurlCurl(b_index2,d_index1) = CurlCurl(b_index2,d_index1) -mu{jd,i}(1,1)*(i+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右下角
%             CurlCurl(b_index2,d_index2) = CurlCurl(b_index2,d_index2) -mu{jd,i}(1,2)*(i-1)/(i-1)/4/dr/dz;
%             CurlCurl(b_index2,d_index3) = CurlCurl(b_index2,d_index3) -mu{jd,i}(1,3)*(i-1)/(i-1)/4/dr/dz; 
%             % S(b_index2) = 0;
%             %t方向的系数，行为index3的系数
%             %这里只用计算Laplace那部分,index3为CurlCurl第index3行，为（j，i）点处theta方向的源
%             %c点取消
% %             CurlCurl(b_index3,c_index3) = CurlCurl(b_index3,c_index3) + (i-1+1/2)/(i-1)/dr^2;
%             CurlCurl(b_index3,a_index3) = (i-1-1/2)/(i-1)/dr^2;
%             CurlCurl(b_index3,e_index3) = 1/dz^2;
%             CurlCurl(b_index3,d_index3) = 1/dz^2;
%             CurlCurl(b_index3,b_index3) = -((i-1/2)/(i)/dr^2 + CurlCurl(b_index3, d_index3) + CurlCurl(b_index3, e_index3))-1/((i-1)*dr)^2;
            

            %定值边界条件
            CurlCurl(b_index1,b_index1) = CurlCurl(b_index1,b_index1) + -1; %子矩阵为单位对角矩阵
            CurlCurl(b_index2,b_index2) = CurlCurl(b_index2,b_index2) + -1; %后面对CurCurl取负号，但对于边界条件为系数为1，因此这里提前反号
            CurlCurl(b_index3,b_index3) = CurlCurl(b_index3,b_index3) + -1; %后面对CurCurl取负号，但对于边界条件为系数为1，因此这里提前反号 


        
        elseif i == 1 %中心轴旋转边界条件
            
%             S(b_index1) = 0;
            %il = i -1 = 0
            %先计算Laplace那部分,b_index1为CurlCurl第b_index1行，与E数列相乘后等于S数列第b_index1行，为（j，i）点处r方向的源
            %CurlCurl(b_index1,a_index1) = (i-1+1/2-1/2)/(i-1+1/2)/dr^2;%此项为0，b点系数中对应的项的系数也为0
            CurlCurl(b_index1,c_index1) = CurlCurl(b_index1,c_index1) + (i-1+1/2+1/2)/(i-1+1/2)/dr^2;%i+1/2
            CurlCurl(b_index1,e_index1) = CurlCurl(b_index1,e_index1) + 1/dz^2;
            CurlCurl(b_index1,d_index1) = CurlCurl(b_index1,d_index1) + 1/dz^2;
            CurlCurl(b_index1,b_index1) = CurlCurl(b_index1,b_index1) + -((i-1+1/2+1/2)/(i-1+1/2)/dr^2 + 1/dz^2 + 1/dz^2)-1/((i-1+1/2)*dr)^2;
            %再加上散度的梯度那部分
            %Yee,Er在r方向边心，a点对应的与b点的Er值，mu值和半径r值关于中心轴对称，
            %同时在系数矩阵中缺少此时a，g,f的系数，因此需要将这些系数的取消带来的影响也写入其它系数中
            %和“1”有关的系数是作用在Er上的，因此半径为(i+1/2-1)*dr，中间的1/2不能省。下面把Er的系数列出来            
            %取消a1系数，由于此时Er(il)=Er(i),直接在系数b1中消去和al对应的项
            %CurlCurl(b_index1,a_index1) = CurlCurl(b_index1,a_index1) + mu{j,il}(1,il)*2*(il+1/2-1)/(il+1/2-1+i+1/2-1)/dr^2;%与E1相乘的项，左
            CurlCurl(b_index1,b_index1) = CurlCurl(b_index1,b_index1) - mu{j,i}(1,1)*2*((i+1/2-1)/(ir+1/2-1+i+1/2-1))/dr^2;%与E1相乘的项，中
            %取消f1系数，但由于此时Er(il)=Er(i)，可以将其影响转移到d1中，
            %CurlCurl(b_index1,f_index1) = mu{jd,il}(2,1)*1/4/dr/dz;%左下角,与E1相乘的项
            CurlCurl(b_index1,d_index1) = CurlCurl(b_index1,d_index1) + mu{jd,i}(2,1)*1/4/dr/dz;
            %取消g1系数，但由于此时Er(il)=Er(i)，可以将其影响转移到e1中，
            %CurlCurl(b_index1,g_index1) = -mu{ju,il}(2,1)*1/4/dr/dz;%左上角,与E1相乘的项
            CurlCurl(b_index1,e_index1) = CurlCurl(b_index1,e_index1) - mu{ju,i}(2,1)*1/4/dr/dz;
            %其它项不变,但il要变为i
            CurlCurl(b_index1,c_index1) = CurlCurl(b_index1,c_index1) + mu{j,ir}(1,1)*2*(ir+1/2-1)/(ir+1/2-1+i+1/2-1)/dr^2;%与E1相乘的项，右
            CurlCurl(b_index1,i_index1) = CurlCurl(b_index1,i_index1) + mu{ju,ir}(2,1)*1/4/dr/dz;%右上角,与E1相乘的项            
            CurlCurl(b_index1,h_index1) = CurlCurl(b_index1,h_index1) + -mu{jd,ir}(2,1)*1/4/dr/dz;%右下角,与E1相乘的项
            
            %Ez在中心对称轴两侧（ir和il）是相等的;
            %下面把Ez的系数列出来,和“2”有关的
            %取消a2系数，由于此时Ez(il)=Ez(ir),直接在系数c2中加上和a2对应的项
            %CurlCurl(b_index1,a_index2) = mu{j,il}(1,2)*2*(il-1)/(il-1+i-1)/dr^2;%与E2相乘的项,
            CurlCurl(b_index1,c_index2) = CurlCurl(b_index1,c_index2) + mu{j,ir}(1,2)*2*(ir-1)/(ir-1+i-1)/dr^2 + mu{j,ir}(1,2)*2*(ir-1)/(ir-1+i-1)/dr^2;%与E2相乘的项
            %取消f2系数，但由于此时Er(il)=Er(ir)，可以将其影响转移到h2中，这会使得h2为零
            %CurlCurl(b_index1,f_index2) = mu{jd,il}(2,2)*1/4/dr/dz;
            %CurlCurl(b_index1,h_index2) = -mu{jd,ir}(2,2)*1/4/dr/dz + mu{jd,ir}(2,2)*1/4/dr/dz;
            CurlCurl(b_index1,h_index2) = CurlCurl(b_index1,h_index2) + 0;
            %取消g2系数，但由于此时Er(il)=Er(ir)，可以将其影响转移到i2中,这会使得i2为零            
            %CurlCurl(b_index1,g_index2) = -mu{ju,il}(2,2)*1/4/dr/dz;
            %CurlCurl(b_index1,i_index2) = mu{ju,ir}(2,2)*1/4/dr/dz + -mu{ju,ir}(2,2)*1/4/dr/dz;
            CurlCurl(b_index1,i_index2) = CurlCurl(b_index1,i_index2) + 0;
            %其它项不变,但要将il变为ir          
            CurlCurl(b_index1,b_index2) = CurlCurl(b_index1,b_index2) + -mu{j,i}(1,2)*(2*(i-1)/(ir-1+i-1)+2*(i-1)/(ir-1+i-1))/dr^2;%与E2相乘的项项
            
            
            %但是角向的Etheta在中心轴两侧（ir和il）应该是相反的，中心轴处（i）为0，也就是说为拐点
            %下面把Et的系数列出来,和“3”有关的
            %取消a3系数，由于此时Et(il)= -Et(ir),，可以将其影响转移到c3中,这会使得c3为零   
            %CurlCurl(b_index1,a_index3) = mu{j,il}(1,3)*2*(il-1)/(il-1+i-1)/dr^2;%与E3相乘的项
            %CurlCurl(b_index1,c_index3) = mu{j,ir}(1,3)*2*(ir-1)/(ir-1+i-1)/dr^2 - mu{j,il}(1,3)*2*(ir-1)/(ir-1+i-1)/dr^2;%与E3相乘的项
            CurlCurl(b_index1,c_index3) = CurlCurl(b_index1,c_index3) + 0;
            %取消f3系数，但由于此时Et(il)= -Et(ir)，可以将其影响转移到h3中
            %CurlCurl(b_index1,f_index3) = mu{jd,il}(2,3)*1/4/dr/dz;
            CurlCurl(b_index1,h_index3) = CurlCurl(b_index1,h_index3) + -mu{jd,ir}(2,3)*1/4/dr/dz - mu{jd,ir}(2,3)*1/4/dr/dz;
            %取消g3系数，但由于此时Et(il)= -Et(ir)，可以将其影响转移到i3中
            %CurlCurl(b_index1,g_index3) = -mu{ju,il}(2,3)*1/4/dr/dz;
            CurlCurl(b_index1,i_index3) = CurlCurl(b_index1,i_index3) + mu{ju,ir}(2,3)*1/4/dr/dz + mu{ju,ir}(2,3)*1/4/dr/dz;
            %其它项不变,但要将il变为ir            
            CurlCurl(b_index1,b_index3) = CurlCurl(b_index1,b_index3) + -mu{j,i}(1,3)*(2*(i-1)/(ir-1+i-1)+2*(i-1)/(ir-1+i-1))/dr^2;%与E3相乘的项
           
            
 
            
            %z方向的系数，行为index2的系数，
            %这里由于r（i）会在散度的梯度的第一项中作为g，i，f，h四个点的系数上分母，这对于Ez还好，因为g和i，f和h由于对称可以消去，
            
            %先计算Laplace那部分,index2为CurlCurl第index2行，与E数列相乘后等于S数列第index2行，为（j，i）点处z方向的源
            %CurlCurl(b_index2,c_index2)这一项在系数矩阵中没有位置，
            %如果按照a和c点的Ez方向相同，a和c点系数相加到c，虽然此时ri=0，但分母ri-1/2和ri+1/2之和也为0，两者比为2，保留在c的系数里
            % CurlCurl(b_index2,c_index2) = (i-1+1/2)/(i-1)/dr^2;
            % CurlCurl(b_index2,a_index2) = (i-1-1/2)/(i-1)/dr^2;
            CurlCurl(b_index2,c_index2) = CurlCurl(b_index2,c_index2) + 2*1/dr^2;
            CurlCurl(b_index2,e_index2) = CurlCurl(b_index2,e_index2) + 1/dz^2;
            CurlCurl(b_index2,d_index2) = CurlCurl(b_index2,d_index2) + 1/dz^2;
            CurlCurl(b_index2,b_index2) = CurlCurl(b_index2,b_index2) + -(2*1/dr^2 + 1/dz^2 + 1/dz^2);
            
            %再加上散度的梯度那部分
            %Yee,Er在r方向边心，il点对应的与i点的Er值，mu值和半径r值关于中心轴对称，下面先列Er系数
            %取消g1系数，由于此时Er(il)=Er(i),，可以将其影响转移到e1中
            %CurlCurl(b_index2,g_index1) = -mu{ju,il}(1,1)*(il+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,左上角
            CurlCurl(b_index2,e_index1) = CurlCurl(b_index2,e_index1) + mu{ju,i}(2,1)/dz^2 - mu{ju,i}(1,1)*(i+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,上
            %取消f1系数，由于此时Er(il)=Er(i),，可以将其影响转移到d1中
            %CurlCurl(b_index2,f_index1) = mu{jd,il}(1,1)*(il+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,左下角
            CurlCurl(b_index2,d_index1) = CurlCurl(b_index2,d_index1) + mu{jd,i}(2,1)/dz^2 + mu{jd,i}(1,1)*(i+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项，下
            %其它项不变
            CurlCurl(b_index2,b_index1) = CurlCurl(b_index2,b_index1) + -mu{j,i}(2,1)*2/dz^2;%与E1相乘的项,中
            CurlCurl(b_index2,i_index1) = CurlCurl(b_index2,i_index1) + mu{ju,ir}(1,1)*(ir+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右上角
            CurlCurl(b_index2,h_index1) = CurlCurl(b_index2,h_index1) + -mu{jd,ir}(1,1)*(ir+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右下角
            
            %Ez在中心对称轴两侧（ir和il）是相等的;
            %下面把Ez的系数列出来,和“2”有关的
            %取消g2系数，由于此时Ez(il)=Ez(ir),，可以将其影响转移到i2中，也就等于0
            %CurlCurl(b_index2,g_index2) = -mu{ju,il}(1,2)*(il-1)/(i-1)/4/dr/dz;
            %CurlCurl(b_index2,i_index2) = mu{ju,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz - mu{ju,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz;%与E2相乘的项
            CurlCurl(b_index2,i_index2) = CurlCurl(b_index2,i_index2) + 0;
            %取消f2系数，由于此时Ez(il)=Ez(ir)，可以将其影响转移到h2中，也就等于0
            %CurlCurl(b_index2,f_index2) = mu{jd,il}(1,2)*(il-1)/(i-1)/4/dr/dz;%左下角
            %CurlCurl(b_index2,h_index2) = -mu{jd,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz + mu{jd,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz;
            CurlCurl(b_index2,h_index2) = CurlCurl(b_index2,h_index2) + 0;
            %其它项不变
            CurlCurl(b_index2,b_index2) = CurlCurl(b_index2,b_index2) - mu{j,i}(2,2)*2/dz^2;
            CurlCurl(b_index2,e_index2) = CurlCurl(b_index2,e_index2) + mu{ju,i}(2,2)/dz^2;%与E2相乘的项
            CurlCurl(b_index2,d_index2) = CurlCurl(b_index2,d_index2) + mu{jd,i}(2,2)/dz^2;%与E2相乘的项
            
            
            %但是角向的Etheta在中心轴两侧（ir和il）应该是相反的，中心轴处（i）为0，也就是说为拐点
            %下面把Et的系数列出来,和“3”有关的
            %取消g3系数，由于此时Et(il)= -Et(ir)，可以将其影响转移到i3中
            %CurlCurl(b_index2,g_index3) = -mu{ju,il}(1,3)*(il-1)/(i-1)/4/dr/dz;
            %CurlCurl(b_index2,i_index3) = mu{ju,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz + mu{ju,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz;
            %但在中心轴会于到i-1=0的问题，也就半径为0，出现奇点。这是需要重新推导差分式，并利用中心轴处的Etheta=0的性质和1/r一起消去，可参考文档FieldSolver。
            CurlCurl(b_index2,i_index3) = CurlCurl(b_index2,i_index3) + mu{ju,ir}(1,3)/4/dr/dz + mu{ju,ir}(1,3)/4/dr/dz;
            %取消f3系数，由于此时Et(il)= -Et(ir)，可以将其影响转移到h3中
            %CurlCurl(b_index2,f_index3) = mu{jd,il}(1,3)*(il-1)/(i-1)/4/dr/dz;%左下角
            %CurlCurl(b_index2,h_index3) = -mu{jd,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz - mu{jd,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz; 
            %但在中心轴会于到i-1=0的问题，也就半径为0，出现奇点。这是需要重新推导差分式，并利用中心轴处的Etheta=0的性质和1/r一起消去，可参考文档FieldSolver。
            CurlCurl(b_index2,h_index3) = CurlCurl(b_index2,h_index3) + -mu{jd,ir}(1,3)/4/dr/dz - mu{jd,ir}(1,3)/4/dr/dz; 
            %其它项不变
            CurlCurl(b_index2,b_index3) = CurlCurl(b_index2,b_index3) - mu{j,i}(2,3)*2/dz^2;
            CurlCurl(b_index2,e_index3) = CurlCurl(b_index2,e_index3) + mu{ju,i}(2,3)/dz^2;%与E2相乘的项
            CurlCurl(b_index2,d_index3) = CurlCurl(b_index2,d_index3) + mu{jd,i}(2,3)/dz^2;%与E2相乘的项
            
            
            
            
            
            % %t方向的系数，行为index3的系数
            % %这里只用计算Laplace那部分,index3为CurlCurl第index3行，为（j，i）点处theta方向的源
            % %但是由于Etheta是反对称，因此会出现NaN，同时Etheta在中心轴也会衰减到0，其值并不为无限
            % %因此可以直接将中心轴的Etheta作为边界条件。其相关系数设为1，对应的源项Stheta设为0.
            % % CurlCurl(b_index3,c_index3) = (i-1+1/2)/(i-1)/dr^2;
            % % CurlCurl(b_index3,a_index3) = (i-1-1/2)/(i-1)/dr^2;
            % CurlCurl(b_index3,c_index3) = 0;%i+1/2
            % CurlCurl(b_index3,e_index3) = 1/dz^2;
            % CurlCurl(b_index3,d_index3) = 1/dz^2;
            % CurlCurl(b_index3,b_index3) = -(CurlCurl(b_index3,c_index3) + CurlCurl(b_index3, d_index3) + CurlCurl(b_index3, e_index3))-1/((i-1+1/4)*dr)^2;
            
            %若将中心轴处的Etheta置0，作为边界条件，则：
            % 但是由于Etheta是反对称，因此会出现NaN，同时Etheta在中心轴也会衰减到0，其值并不为无限
            % 因此可以直接将中心轴的Etheta作为边界条件。其相关系数设为1，对应的源项Stheta设为0.
%             CurlCurl(b_index3,c_index3) = 0;%i+1/2
%             CurlCurl(b_index3,e_index3) = 0;
%             CurlCurl(b_index3,d_index3) = 0;
            CurlCurl(b_index3,b_index3) = CurlCurl(b_index3,b_index3) + -1; %后面对CurCurl取负号，但对于边界条件为系数为1，因此这里提前反号
%             S(b_index3) = 0;
            
%         elseif i==rend %
%             LEr(index,a_index) = (i-1+1/2+1/2)/(i-1+1/2)/dr^2+(i-1+1/2-1/2)/(i-1+1/2)/dr^2;%A(i+1)=A(i-1)
%             LEr(index,e_index) = 1/dz^2;
%             LEr(index,d_index) = 1/dz^2;
%             LEr(index,b_index) = -(2*LEr(index,a_index) + LEr(index, d_index) + LEr(index, e_index))-1/((i-1+1/2)*dr)^2;
%             jr(index) = 0;
% 
%             LEz(index,a_index) = (i-1+1/2)/(i-1)/dr^2+(i-1-1/2)/(i-1)/dr^2;%A(i+1)=A(i-1)
%             LEz(index,e_index) = 1/dz^2;
%             LEz(index,d_index) = 1/dz^2;
%             LEz(index,b_index) = -(2*LEz(index,a_index) + LEz(index, d_index) + LEz(index, e_index));
%             jz(index) = 0;
%             
%             CurBz(index,a_index) = 1/dr;
%             CurBz(index,e_index) = 0;%1/dz;
%             CurBz(index,d_index) = 0;%1/dz;
%             CurBz(index,b_index) = -(1/dr + CurBz(index, d_index) + CurBz(index, e_index));
%             
%             LEt(index,a_index) = (i-1-1/2)/(i-1)/dr^2;%A(i+1)=A(i-1)(i-1+1/2)/(i-1)/dr^2+
%             LEt(index,e_index) = 1/dz^2;
%             LEt(index,d_index) = 1/dz^2;
%             LEt(index,b_index) = -(2*LEt(index,a_index) + LEt(index, d_index) + LEt(index, e_index))-1/((i-1)*dr)^2;
%             jt(index) = 1;
            
        else %当b点在中间部分时
            %如果要用yee网格，下列Er量（a1,b1,...）系数表达式中r的值要加1/2，参考中心轴边界的处理
            %r方向的系数，在CurlCurl中是第index1行的系数
            %先计算Laplace那部分,index1为CurlCurl第index1行，与E数列相乘后等于S数列第index1行，为（j，i）点处r方向的源
            CurlCurl(b_index1,c_index1) = CurlCurl(b_index1,c_index1) + (i-1+1/2+1/2)/(i-1+1/2)/dr^2;%与E1相乘的项
            CurlCurl(b_index1,a_index1) = CurlCurl(b_index1,a_index1) + (i-1+1/2-1/2)/(i-1+1/2)/dr^2;            
            CurlCurl(b_index1,e_index1) = CurlCurl(b_index1,e_index1) + 1/dz^2;
            CurlCurl(b_index1,d_index1) = CurlCurl(b_index1,d_index1) + 1/dz^2;
            CurlCurl(b_index1,b_index1) = CurlCurl(b_index1,b_index1) + -((i-1+1/2+1/2)/(i-1+1/2)/dr^2 + (i-1+1/2-1/2)/(i-1+1/2)/dr^2 + 1/dz^2 + 1/dz^2)-1/((i-1+1/2)*dr)^2;%中
            
            %再加上散度的梯度那部分
            CurlCurl(b_index1,c_index1) = CurlCurl(b_index1,c_index1) + mu{j,ir}(1,1)*2*(ir+1/2-1)/(ir+1/2-1+i+1/2-1)/dr^2;%与E1相乘的项，右
            CurlCurl(b_index1,c_index2) = CurlCurl(b_index1,c_index2) + mu{j,ir}(1,2)*2*(ir-1)/(ir-1+i-1)/dr^2;%与E2相乘的项
            CurlCurl(b_index1,c_index3) = CurlCurl(b_index1,c_index3) + mu{j,ir}(1,3)*2*(ir-1)/(ir-1+i-1)/dr^2;%与E3相乘的项
            CurlCurl(b_index1,a_index1) = CurlCurl(b_index1,a_index1) + mu{j,il}(1,1)*2*(il+1/2-1)/(il+1/2-1+i+1/2-1)/dr^2;%与E1相乘的项，左
            CurlCurl(b_index1,a_index2) = CurlCurl(b_index1,a_index2) + mu{j,il}(1,2)*2*(il-1)/(il-1+i-1)/dr^2;%与E2相乘的项
            CurlCurl(b_index1,a_index3) = CurlCurl(b_index1,a_index3) + mu{j,il}(1,3)*2*(il-1)/(il-1+i-1)/dr^2;%与E3相乘的项
            CurlCurl(b_index1,b_index1) = CurlCurl(b_index1,b_index1) - mu{j,i}(1,1)*2*((i+1/2-1)/(ir+1/2-1+i+1/2-1)+(i+1/2-1)/(il+1/2-1+i+1/2-1))/dr^2;%与E1相乘的项，中
            CurlCurl(b_index1,b_index2) = CurlCurl(b_index1,b_index2) + -mu{j,i}(1,2)*(2*(i-1)/(ir-1+i-1)+2*(i-1)/(il-1+i-1))/dr^2;%与E2相乘的项
            CurlCurl(b_index1,b_index3) = CurlCurl(b_index1,b_index3) + -mu{j,i}(1,3)*(2*(i-1)/(ir-1+i-1)+2*(i-1)/(il-1+i-1))/dr^2;%与E3相乘的项
            CurlCurl(b_index1,f_index1) = CurlCurl(b_index1,f_index1) + mu{jd,il}(2,1)*1/4/dr/dz;%左下角,与E1相乘的项
            CurlCurl(b_index1,f_index2) = CurlCurl(b_index1,f_index2) + mu{jd,il}(2,2)*1/4/dr/dz;
            CurlCurl(b_index1,f_index3) = CurlCurl(b_index1,f_index3) + mu{jd,il}(2,3)*1/4/dr/dz;
            CurlCurl(b_index1,i_index1) = CurlCurl(b_index1,i_index1) + mu{ju,ir}(2,1)*1/4/dr/dz;%右上角,与E1相乘的项
            CurlCurl(b_index1,i_index2) = CurlCurl(b_index1,i_index2) + mu{ju,ir}(2,2)*1/4/dr/dz;
            CurlCurl(b_index1,i_index3) = CurlCurl(b_index1,i_index3) + mu{ju,ir}(2,3)*1/4/dr/dz;
            CurlCurl(b_index1,g_index1) = CurlCurl(b_index1,g_index1) -mu{ju,il}(2,1)*1/4/dr/dz;%左上角,与E1相乘的项
            CurlCurl(b_index1,g_index2) = CurlCurl(b_index1,g_index2) -mu{ju,il}(2,2)*1/4/dr/dz;
            CurlCurl(b_index1,g_index3) = CurlCurl(b_index1,g_index3) -mu{ju,il}(2,3)*1/4/dr/dz;
            CurlCurl(b_index1,h_index1) = CurlCurl(b_index1,h_index1) + -mu{jd,ir}(2,1)*1/4/dr/dz;%右下角,与E1相乘的项
            CurlCurl(b_index1,h_index2) = CurlCurl(b_index1,h_index2) + -mu{jd,ir}(2,2)*1/4/dr/dz;
            CurlCurl(b_index1,h_index3) = CurlCurl(b_index1,h_index3) + -mu{jd,ir}(2,3)*1/4/dr/dz;
            
            % %设置b点的源项
            % S(b_index1) = 0;
            
            %z方向的系数，行为index2的系数
            %先计算Laplace那部分,index2为CurlCurl第index2行，与E数列相乘后等于S数列第index2行，为（j，i）点处z方向的源
            CurlCurl(b_index2,c_index2) = CurlCurl(b_index2,c_index2) + (i-1+1/2)/(i-1)/dr^2;
            CurlCurl(b_index2,a_index2) = CurlCurl(b_index2,a_index2) + (i-1-1/2)/(i-1)/dr^2;
            CurlCurl(b_index2,e_index2) = CurlCurl(b_index2,e_index2) + 1/dz^2;
            CurlCurl(b_index2,d_index2) = CurlCurl(b_index2,d_index2) + 1/dz^2;
            CurlCurl(b_index2,b_index2) = CurlCurl(b_index2,b_index2) + -((i-1+1/2)/(i-1)/dr^2 + (i-1-1/2)/(i-1)/dr^2 + 1/dz^2 + 1/dz^2);

            %再加上散度的梯度那部分
            CurlCurl(b_index2,e_index1) = CurlCurl(b_index2,e_index1) + mu{ju,i}(2,1)/dz^2;%与E1相乘的项,上
            CurlCurl(b_index2,e_index2) = CurlCurl(b_index2,e_index2) + mu{ju,i}(2,2)/dz^2;%与E2相乘的项
            CurlCurl(b_index2,e_index3) = CurlCurl(b_index2,e_index3) + mu{ju,i}(2,3)/dz^2;%与E3相乘的项
            CurlCurl(b_index2,d_index1) = CurlCurl(b_index2,d_index1) + mu{jd,i}(2,1)/dz^2;%与E1相乘的项，下
            CurlCurl(b_index2,d_index2) = CurlCurl(b_index2,d_index2) + mu{jd,i}(2,2)/dz^2;%与E2相乘的项
            CurlCurl(b_index2,d_index3) = CurlCurl(b_index2,d_index3) + mu{jd,i}(2,3)/dz^2;%与E3相乘的项
            CurlCurl(b_index2,b_index1) = CurlCurl(b_index2,b_index1) + -mu{j,i}(2,1)*2/dz^2;%与E1相乘的项,中
            CurlCurl(b_index2,b_index2) = CurlCurl(b_index2,b_index2) - mu{j,i}(2,2)*2/dz^2;
            CurlCurl(b_index2,b_index3) = CurlCurl(b_index2,b_index3) -mu{j,i}(2,3)*2/dz^2;
            CurlCurl(b_index2,f_index1) = CurlCurl(b_index2,f_index1) + mu{jd,il}(1,1)*(il+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,左下角
            CurlCurl(b_index2,f_index2) = CurlCurl(b_index2,f_index2) + mu{jd,il}(1,2)*(il-1)/(i-1)/4/dr/dz;%左下角
            CurlCurl(b_index2,f_index3) = CurlCurl(b_index2,f_index3) + mu{jd,il}(1,3)*(il-1)/(i-1)/4/dr/dz;%左下角
            CurlCurl(b_index2,i_index1) = CurlCurl(b_index2,i_index1) + mu{ju,ir}(1,1)*(ir+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右上角
            CurlCurl(b_index2,i_index2) = CurlCurl(b_index2,i_index2) + mu{ju,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz;
            CurlCurl(b_index2,i_index3) = CurlCurl(b_index2,i_index3) + mu{ju,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz;
            CurlCurl(b_index2,g_index1) = CurlCurl(b_index2,g_index1) -mu{ju,il}(1,1)*(il+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,左上角
            CurlCurl(b_index2,g_index2) = CurlCurl(b_index2,g_index2) -mu{ju,il}(1,2)*(il-1)/(i-1)/4/dr/dz;
            CurlCurl(b_index2,g_index3) = CurlCurl(b_index2,g_index3) -mu{ju,il}(1,3)*(il-1)/(i-1)/4/dr/dz;
            CurlCurl(b_index2,h_index1) = CurlCurl(b_index2,h_index1) + -mu{jd,ir}(1,1)*(ir+1/2-1)/(i+1/2-1)/4/dr/dz;%与E1相乘的项,右下角
            CurlCurl(b_index2,h_index2) = CurlCurl(b_index2,h_index2) + -mu{jd,ir}(1,2)*(ir-1)/(i-1)/4/dr/dz;
            CurlCurl(b_index2,h_index3) = CurlCurl(b_index2,h_index3) + -mu{jd,ir}(1,3)*(ir-1)/(i-1)/4/dr/dz;   
            % S(b_index2) = 0;
            
            %t方向的系数，行为index3的系数
            %这里只用计算Laplace那部分,index3为CurlCurl第index3行，为（j，i）点处theta方向的源
            CurlCurl(b_index3,c_index3) = CurlCurl(b_index3,c_index3) + (i-1+1/2)/(i-1)/dr^2;
            CurlCurl(b_index3,a_index3) = CurlCurl(b_index3,a_index3) + (i-1-1/2)/(i-1)/dr^2;
            CurlCurl(b_index3,e_index3) = CurlCurl(b_index3,e_index3) + 1/dz^2;
            CurlCurl(b_index3,d_index3) = CurlCurl(b_index3,d_index3) + 1/dz^2;
            CurlCurl(b_index3,b_index3) = CurlCurl(b_index3,b_index3) + -((i-1+1/2)/(i-1)/dr^2 + (i-1-1/2)/(i-1)/dr^2 + 1/dz^2 + 1/dz^2)-1/((i-1)*dr)^2;
            % S(b_index3) = 0;
            
        end 
        
        %% 边界条件
        %     S(b_index1) = 0;
        %     S(b_index2) = 0;
        %     S(b_index3) = 0;



        %% 源项（不在边界处）
%         % 圆柱外壁Nr处的源项（由解析解获得），验证轴向电场
%             S(b_index1) = 0;
%             S(b_index2) = 0;%Ez1(rend);
%             S(b_index3) = 0;

        if j==round(zend/2)% &i==(Nc)% 
            S(b_index2) = -1*mu0*dj/dt;%圆柱导体z向电流变化
%             S(b_index3) = mu0*1/dt;%-mu0*1/dt;%圆柱侧壁theta向电流变化
%         elseif i==(rend-4)
%             jt(index) = 1/2;
        end
        
%         if j==(round(Nz/2))% & j==round(zend/2)
%             S(b_index1) = -1%-1*mu0*dj/dt;%r向电流变化
%         end
                % %无限长螺线管边界，验证环向电场
        if i == Nr
            S(b_index1) = 0;
            S(b_index2) = 0;
            S(b_index3) = 1;
        end
    end
end

CurlCurl = -1*CurlCurl;
Sp = sparse(CurlCurl);
[row, col, values]  = find(Sp);
A = [row, col, values];
%% 求解
rk = rank(CurlCurl);
x = CurlCurl\S;

%将解分解为三个方向
x1 = x(1:3:end);
x2 = x(2:3:end);
x3 = x(3:3:end);
E1 = reshape(x1, Nr, Nz)';
E2 = reshape(x2, Nr, Nz)';
E3 = reshape(x3, Nr, Nz)';
S1 = S(1:3:end);
S2 = S(2:3:end);
S3 = S(3:3:end);
S1 = reshape(S1, Nr, Nz)';
S2 = reshape(S2, Nr, Nz)';
S3 = reshape(S3, Nr, Nz)';


%由于单独使用诺伊曼边界条件无法唯一确定解，会相差一个常数，现在要“锚定一个点”，设中心轴处的Ez=0
% E2(:,1)
% for i = rend:-1:1
%     E2(:,i) = E2(:,i) - E2(:,1)
% end

%% 作图
figure('Position', [100, 100, 500, 400]);
contourf(gridr', gridz', E1, 20)
title('E1')
xlabel('r')
ylabel('z')

figure('Position', [100, 100, 500, 400]);
contourf(gridr', gridz', E2, 20)
title('E2')
xlabel('r')
ylabel('z')

figure('Position', [100, 100, 500, 400]);
contourf(gridr', gridz', E3, 20)
title('E3')
xlabel('r')
ylabel('z')

figure('Position', [100, 100, 500, 400]);
contourf(gridr', gridz', S1, 20)
title('S1')
xlabel('r')
ylabel('z')

figure('Position', [100, 100, 500, 400]);
contourf(gridr', gridz', S2, 20)
title('S2')
xlabel('r')
ylabel('z')

figure('Position', [100, 100, 500, 400]);
contourf(gridr', gridz', S3, 20)
title('S3')
xlabel('r')
ylabel('z')

%%
figure()
plot(r,E2(round(Nz/2),:),'b',r,Ez1(1:length(r)),'r')
legend('E2','Ez1')


%%
for i = zstart:(zend-1)
    Br(i, :) = E3(i+1, rstart:rend) - E3(i, rstart:rend);
end
Br(zend,:) = E3(zstart, rstart:rend) - E3(zend-1, rstart:rend);%对称边界条件
Br = Br / dz;

for j = rstart:(rend-1)
    Bz(:, j) = ((j-1)*E3(zstart:zend, j) - (j)*E3(zstart:zend, j+1))/(j-0.5);
end
Bz(:, rend) = 0;%已知边界条件
Bz = Bz / dr;

for i = zstart:(zend-1)
    for j = rstart:(rend-1)
        Bt(i, j) = (E2(i, j+1) - E2(i, j))/dr + (E1(i, j) - E1(i+1, j))/dz;
    end
end
for j = rstart:(rend-1)
    Bt(zend, j) = (E2(zend, j+1) - E2(zend, j))/dr + (E1(zend, j) - E1(zstart, j))/dz;%对称边界条件
end
Bt(:, rend) = 0;%已知边界条件

Br = -dt*Br;
Bz = -dt*Bz;
Bt = -dt*Bt;
%%
% for k=1:1
%     
%     Bz(zstart:zend,rstart:rend) = sin(2*pi*t(k)/1e-9);%exp(t(k))-t(k);%sin(2*pi*t(k)/1e6);
%    
    %     for j = zstart+1:zend
    %         CurlB(1, j, :) = Bt(j, rstart:rend) - Bt(j-1, rstart:rend)
    %     end
    %     CurlB(1, zstart, :) = Bt(zstart, rstart:rend) - Bt(zend, rstart:rend)%对称边界条件
    %     CurlB(1, :, :) = CurlB(1, :, :)/dz
    %
    %     for i = rstart+1:rend
    %         CurlB(2, :, i) = (Bt(zstart:zend,i) - Bt(zstart:zend,i-1))/dr + (Bt(zstart:zend,i) + Bt(zstart:zend,i-1))/2/((i-1)*dr)
    %     end
    %     CurlB(2, :, rstart) = 2*Bt(zstart:zend,rstart)/dr + Bt(zstart:zend,rstart)/(dr/2)%中性旋转边界条件
    %
    %     for i = rstart+1:rend
    %         for j = zstart+1:zend
    %             CurlB(3, j, i) = (Bz(j,i) - Bz(j,i-1))/dr - (Br(j, i) - Br(j-1, i))/dz
    %         end
    %         CurlB(3, zstart, i) = (Bz(zstart,i) - Bz(zstart,i-1))/dr - (Br(zstart, i) - Br(zend, i))/dz
    %     end
    %     CurlB(3, zstart+1:zend, rstart) = - (Br(zstart+1:zend, rstart) - Br(zstart:zend-1, rstart))/dz%中性旋转边界条件
    %     CurlB(3, zstart, rstart) = (Br(zstart, rstart) - Br(zend, rstart))/dz%中性旋转边界条件
    
    %     CurlB = CalcurlBfromlastB(Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz);
%     
%     
%     
%     CurlB = CalcurlBfromlastB(Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz);
%     Er(:,:) = Er(:,:) + dt*(CurlB{1}(:,:)*c^2-mu0*Jr(:,:));
%     Ez(:,:) = Ez(:,:) + dt*(CurlB{2}(:,:)*c^2-mu0*Jz(:,:));
%     Et(:,:) = Et(:,:) + dt*(CurlB{3}(:,:)*c^2-mu0*Jt(:,:));
%     
%     
%     %     [Er,Ez,Et] = SolverAmperesLaw(Er,Ez,Et,Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz)
%     
%     CurlE = CalcurlEfromlastE(Er,Ez,Et,zstart,zend,rstart,rend,dr,dz);
%     Br(:,:) = Br(:,:) - dt*CurlE{1}(:,:);
%     Bz(:,:) = Bz(:,:) - dt*CurlE{2}(:,:);
%     Bt(:,:) = Bt(:,:) - dt*CurlE{3}(:,:);
%     
%     %     [Br,Bz,Bt] = SolverFaradayslaw(Er,Ez,Et,Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz);
%     
%     figure(k)
%     yyaxis left
%     plot(r+dr/2,Bz(zend,:))
%     yyaxis right
%     plot(r,Et(zend,:))
%     
%     hold on
%     %     pcolor(gridz',gridr',Bz);
%     %     colormap('jet');
%     %     cb = colorbar;
%     
% end

% %%
% function [Er,Ez,Et] = SolverAmperesLaw(Er,Ez,Et,Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz)
% 
% CurlB = CalcurlBfromlastB(Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz);
% Er(:,:) = Er(:,:) + dt*CurlB{1}(:,:);
% Ez(:,:) = Er(:,:) + dt*CurlB{2}(:,:);
% Er(:,:) = Et(:,:) + dt*CurlB{3}(:,:);
% 
% end
% 
% 
% function [Br,Bz,Bt] = SolverFaradayslaw(Er,Ez,Et,Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz)
% 
% CurlE = CalcurlEfromlastE(Er,Ez,Et,zstart,zend,rstart,rend,dr,dz);
% Br(:,:) = Br(:,:) + dt*CurlE{1}(:,:);
% Bz(:,:) = Br(:,:) + dt*CurlE{2}(:,:);
% Br(:,:) = Bt(:,:) + dt*CurlE{3}(:,:);
% 
% end
% 
% 
% function CurlE = CalcurlEfromlastE(Er,Ez,Et,zstart,zend,rstart,rend,dr,dz)
% 
% for j = zstart:zend-1
%     CurlE{1}(j, :) = Et(j+1, rstart:rend) - Et(j, rstart:rend);
% end
% CurlE{1}(zend, :) = Et(zstart, rstart:rend) - Et(zend, rstart:rend);%周期边界条件
% CurlE{1}(:, :) = CurlE{1}(:, :)/dz;
% 
% for i = rstart:rend-1
%     CurlE{2}(:, i) = ( Et(zstart:zend,i+1)-Et(zstart:zend,i) )/dr + ( Et(zstart:zend,i+1)+Et(zstart:zend,i) )/2/((i+0.5)*dr);
% end
% CurlE{2}(:, rend) = -Et(zstart:zend,rend)/dr + Et(zstart:zend,rend)/((rend+0.5)*dr);%反射边界条件
% 
% for i = rstart:rend-1
%     for j = zstart:zend-1
%         CurlE{3}(j, i) = ( Ez(j,i+1)-Ez(j,i) )/dr - ( Er(j+1, i)-Er(j, i) )/dz;
%     end
%     CurlE{3}(zend, i) = ( Ez(zend,i+1)-Ez(zend,i) )/dr - ( Er(zstart, i)-Er(zend, i) )/dz;%周期边界条件
% end
% CurlE{3}(zstart:zend-1, rend) = -Ez(zstart:zend-1, rend)/dr- ( Er(zstart+1:zend, rend)-Er(zstart:zend-1, rend) )/dz;%金属边界条件
% CurlE{3}(zend, rend) = ( -Ez(zend,rend) )/dr - ( Er(zstart, rend)-Er(zend, rend) )/dz;%金属边界条件
% 
% end
% 
% 
% function CurlB = CalcurlBfromlastB(Br,Bz,Bt,zstart,zend,rstart,rend,dr,dz)
% 
% for j = zstart+1:zend
%     CurlB{1}(j, :) = ( Bt(j, rstart:rend) - Bt(j-1, rstart:rend))/dz;
% end
% CurlB{1}(zstart, :) = (Bt(zstart, rstart:rend) - Bt(zend, rstart:rend))/dz;%对称边界条件
% 
% for i = rstart+1:rend
%     CurlB{2}(:, i) = (Bt(zstart:zend,i) - Bt(zstart:zend,i-1))/dr + (Bt(zstart:zend,i) + Bt(zstart:zend,i-1))/2/((i-1)*dr);
% end
% CurlB{2}(:, rstart) = 2*Bt(zstart:zend,rstart)/dr + Bt(zstart:zend,rstart)/(dr/2);%中性旋转边界条件
% 
% for i = rstart+1:rend
%     for j = zstart+1:zend
%         CurlB{3}(j, i) = (Bz(j,i) - Bz(j,i-1))/dr - (Br(j, i) - Br(j-1, i))/dz;
%     end
%     CurlB{3}(zstart, i) = (Bz(zstart,i) - Bz(zstart,i-1))/dr - (Br(zstart, i) - Br(zend, i))/dz;
% end
% CurlB{3}(zstart+1:zend, rstart) = - (Br(zstart+1:zend, rstart) - Br(zstart:zend-1, rstart))/dz;%中性旋转边界条件
% CurlB{3}(zstart, rstart) = (Br(zstart, rstart) - Br(zend, rstart))/dz;%中性旋转边界条件
% 
% end