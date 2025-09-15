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
nbrOfSetups =50;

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

eps=[0,0.15,0.30,0.45,0.6]                                                                                                                                                                      ;

%Prepare to save simulation results


SE_all_MR_tot = zeros(K,nbrOfSetups,length(eps));
SE_all_RZF_tot = zeros(K,nbrOfSetups,length(eps));
SE_all_MMSE_tot = zeros(K,nbrOfSetups,length(eps));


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
        [SE_MR,SE_RZF,SE_MMSE] = functionComputeSE_uplink(Hhat,C,D,tau_c,tau_p,nbrOfRealizations,N,K,L,p,eps(i));
        %Save SE values
        SE_all_MR_tot(:,n,i) = SE_MR;
        SE_all_RZF_tot(:,n,i) = SE_RZF;
        SE_all_MMSE_tot(:,n,i) = SE_MMSE;
        




        %Remove large matrices at the end of analyzing this setup
        clear Hhat H B R;

    end
end

linest = ['k-','g-','b-','m-','r-'];

%% Plot simulation results
figure;
hold on; box on;


for i=1 : length(eps)
    plot(sort(reshape(SE_all_MMSE_tot(:,:,i),1,K*nbrOfSetups)),linspace(0,1,K*nbrOfSetups),linest(i),'LineWidth',2);
end
    
xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
ylabel('CDF','Interpreter','Latex');
legend({'er=0','er=0.15','er=0.30','er=0.45','er=0.60'},'Interpreter','Latex','Location','SouthEast');
xlim([0 10]);


hold off
figure;
hold on; box on;


for i=1 : length(eps)
    plot(sort(reshape(SE_all_RZF_tot(:,:,i),1,K*nbrOfSetups)),linspace(0,1,K*nbrOfSetups),linest(i),'LineWidth',2);
end
    
xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
ylabel('CDF','Interpreter','Latex');
legend({'er=0','er=0.15','er=0.30','er=0.45','er=0.60'},'Interpreter','Latex','Location','SouthEast');
xlim([0 10]);

hold off
figure;
hold on; box on;


for i=1 : length(eps)
    plot(sort(reshape(SE_all_MR_tot(:,:,i),1,K*nbrOfSetups)),linspace(0,1,K*nbrOfSetups),linest(i),'LineWidth',2);
end
    
xlabel('Spectral efficiency [bit/s/Hz]','Interpreter','Latex');
ylabel('CDF','Interpreter','Latex');
legend({'er=0','er=0.15','er=0.30','er=0.45','er=0.60'},'Interpreter','Latex','Location','SouthEast');
xlim([0 10]);

