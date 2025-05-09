conda create -n bayes_env python=3.8 -y
conda activate bayes_env

pip install numpy==1.19.5 scipy==1.4.1 matplotlib==3.2.2 pandas==1.1.5 scikit-learn==0.22.2 tqdm==4.62.3 seaborn==0.11.2 japanize-matplotlib==1.1.3 arviz==0.11.4 pymc3==3.11.4 pyro-ppl==1.7.0 torch==1.10.0 gpytorch==1.5.1
