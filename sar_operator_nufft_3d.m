function y = sar_operator_nufft_3d(x,mode,k_x,k_y,k_z,kx_grid,ky_grid,kz_grid,M_x,M_y,M_z)

ratio1= sqrt((M_x*M_y*M_z)/length(k_x));
if (mode== 1) 
    x=reshape(x,M_z,M_y,M_x);
    y =sqrt(M_x*M_y*M_z)*iFGG_3d_type2mod(x,[k_z k_x k_y],6,kz_grid,kx_grid,ky_grid);

elseif (mode == 2) 
    y =1/sqrt(M_x*M_y*M_z)*FGG_3d_type1mod(x,[k_z k_x k_y],[M_z M_x M_y],6,kz_grid,kx_grid,ky_grid);


    y=y(:);
end
end