%     %load tuning curves
% %     load('SIMULATIONS/vel_tuning_polarRDS.mat','W')
% %     W = W - W.*eye(size(W));
% % %     W = W/max(W(:));
% %     sigmaGabor = 0.5*4/3*xx(:)'; %sigma = 4/3*xx(:)';
% %     sigma = 0.25;
%     % W2 = exp(-(xx(:).*cos(tt(:)-tt(:)') - xx(:)').^2./(2*sigma.^2)); %Andre pesi originali (inviluppo exp(.))
%     % W2 = exp(-(xx).^2/(2*sigma^2)).*cos(tt(:)-tt(:)'); %Chessa-Solari model
%     % W2 = cos(xx(:).*cos(tt(:)'-tt(:)) - xx(:)'); %primo modello per introdurre l'opponenza (inviluppo coseno)
%     W2 = exp(-(xx(:).*cos(tt(:)'-tt(:)) - xx(:)').^2./(2*sigmaGabor.^2)).* ...
%     cos(2*pi*1./(4*xx(:)').*(xx(:).*cos(tt(:)'-tt(:)) - xx(:)')); %inviluppo Gabor per gestire la quantità e la posizione dei pesi negativi
%    % W2 = reshape(reshape(W2,8,11,8,11)./max(reshape(W2,8,11,8,11),[],4),88,88);
%     W2(isnan(W2)) = 0;
% 
%     pop_resp(:,:,i) = squeeze(e(2,:,:));
%     sze = size(squeeze(pop_resp(:,:,i)));
%     pop_resp_TunCurves(:,:,i) = reshape((W*reshape(squeeze(pop_resp(:,:,i)),sze(1)*sze(2),[])),sze);
%     pop_resp_BioGautama(:,:,i) = reshape((W2*reshape(squeeze(pop_resp(:,:,i)),sze(1)*sze(2),[])),sze);