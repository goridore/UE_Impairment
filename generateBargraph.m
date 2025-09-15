%This Matlab script generates Figure 5(a) and Figure 5(b) in the paper:
%
%Emil Bjornson, Luca Sanguinetti, “Scalable Cell-Free Massive MIMO
%Systems,” IEEE Transactions on Communications, vol. 68, no. 7, pp.
%4247-4261, July 2020.
%
%Download article: http://arxiv.org/pdf/1908.03119
%
%This is version 1.01 (Last edited: 2020-12-06)
%
%License: This code is licensed under the GPLv2 license. If you in any way
%use this code for research that results in publications, please cite our
%paper as described above.


close all;
clear;


%% Define simulation setup

%Number of Monte-Carlo setups
nbrOfSetups =1;

%Number of channel realizations per setup
nbrOfRealizations = 1000;


    
%Number of APs per setup
L = 100;
    
%Number of antennas per AP
N = 4;
    

%Number of UEs in the network
K = 40;

%Length of coherence block
tau_c = 200;

%Length of pilot sequences
tau_p = 10;


%% Propagation parameters

%Total uplink transmit power per UE (mW)
p = 100;

eps=[0,0.15,0.30,0.45]                                                                                                                                                                      ;

%Prepare to save simulation results

SE_all_MMSE_tot = zeros(length(eps));
GA_SE_all_MMSE_tot = zeros(length(eps));



%% Go through all setups

for i=1:length(eps)
    
    for n = 1:nbrOfSetups

        %Display simulation progress
        disp(['Setup ' num2str(n) ' out of ' num2str(nbrOfSetups) ' for epsilon value of '  num2str(eps(i))]);

        %Generate one setup with UEs and APs at random locations
        [gainOverNoisedB,R,pilotIndex,D] = generateSetup(L,K,N,tau_p,1);

        %Generate channel realizations with estimates and estimation
        %error correlation matrices
        [Hhat,H,B,C] = functionChannelEstimatesHI(R,nbrOfRealizations,L,K,N,tau_p,pilotIndex,p,eps(i));




        %% Original Cell-Free Massive MIMO

        %Compute SE using Propositions 1 and 2
        [SE_MMSE,GA_SE_MMSE] = computeGA_MMSE(H,Hhat,C,D,tau_c,tau_p,nbrOfRealizations,N,K,L,p,eps(i));
        %Save SE values
        SE_all_MMSE_tot(i)= SE_all_MMSE_tot(i) + sum(SE_MMSE)/nbrOfSetups;
        GA_SE_all_MMSE_tot(i)= GA_SE_all_MMSE_tot(i) + sum(GA_SE_MMSE)/nbrOfSetups;





        %Remove large matrices at the end of analyzing this setup
        clear Hhat H B R;

    end
end




%% Plot simulation results

figure;
bar([SE_all_MMSE_tot;GA_SE_all_MMSE_tot]');

xticks(1:length(eps));
xticklabels(eps);

xlabel('Hardware Impairment Level');
ylabel('Average Sum SE[bit/s/Hz]');
legend('MMSE', 'Genie-Aided MMSE');
