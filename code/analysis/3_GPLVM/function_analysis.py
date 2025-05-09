# function.py
import torch
import numpy as np
import pandas as pd
from torch.nn import Parameter
from gpytorch.models import ApproximateGP
from gpytorch.variational import CholeskyVariationalDistribution, VariationalStrategy
from gpytorch.means import ConstantMean
from gpytorch.kernels import ScaleKernel, RBFKernel
from gpytorch.distributions import MultivariateNormal
from gpytorch.priors import NormalPrior
from gpytorch.likelihoods import GaussianLikelihood
from gpytorch.mlls import PredictiveLogLikelihood


class GPLVM(ApproximateGP):
    def __init__(self, n_inducing_points, n_latent_dims, n_data_dims, n_data_points, X_prior_mean):
        batch_shape = torch.Size([n_data_dims])
        inducing_points = torch.randn(n_data_dims, n_inducing_points, n_latent_dims)

        variational_distribution = CholeskyVariationalDistribution(
            inducing_points.size(-2), batch_shape=batch_shape
        )
        variational_strategy = VariationalStrategy(
            self, inducing_points, variational_distribution,
            learn_inducing_locations=True
        )
        super(GPLVM, self).__init__(variational_strategy)

        self.mean_module = ConstantMean(batch_shape=batch_shape)
        self.covar_module = ScaleKernel(
            RBFKernel(batch_shape=batch_shape, ard_num_dims=n_latent_dims),
            batch_shape=batch_shape
        )

        self.register_parameter(name='X', parameter=Parameter(X_prior_mean.clone()))
        self.register_prior(
            name='prior_X', 
            prior=NormalPrior(loc=X_prior_mean, scale=torch.ones_like(X_prior_mean)),
            param_or_closure='X'
        )

    def forward(self, X):
        mean_x = self.mean_module(X)
        covar_x = self.covar_module(X)
        return MultivariateNormal(mean_x, covar_x)



def simulate_gene_expression(N=1000, D=3000, age_range=(20, 80), diseases=('control', 'disease'),
                              p_age_sensitive=0.1, p_disease_sensitive=0.1, p_both=0.05, missing_rate=0.05, random_seed=42):
    np.random.seed(random_seed)

    # Sample metadata
    age = np.random.uniform(*age_range, size=N)
    disease = np.random.choice(diseases, size=N)
    disease_binary = (disease == diseases[1]).astype(float)

    # Gene sensitivity assignment
    age_sensitive_genes = np.random.choice(D, int(p_age_sensitive * D), replace=False)
    disease_sensitive_genes = np.random.choice(D, int(p_disease_sensitive * D), replace=False)
    both_sensitive_genes = np.random.choice(D, int(p_both * D), replace=False)

    # Initialize expression matrix
    X = np.random.normal(loc=0.0, scale=1.0, size=(D, N))

    for g in age_sensitive_genes:
        X[g, :] += 0.025 * (age - np.mean(age))

    for g in disease_sensitive_genes:
        X[g, :] += 0.5 * disease_binary

    for g in both_sensitive_genes:
        X[g, :] += 0.025 * (age - np.mean(age)) * (disease_binary - disease_binary.mean())

    # Add missing values
    mask = np.random.rand(D, N) < missing_rate
    X[mask] = np.nan

    # Create metadata DataFrame
    metadata = pd.DataFrame({
        'Age': age,
        'Disease': disease
    }, index=[f'Sample_{i}' for i in range(N)])

    # Gene association info
    gene_labels = ['none'] * D
    for g in age_sensitive_genes:
        gene_labels[g] = 'age'
    for g in disease_sensitive_genes:
        gene_labels[g] = 'disease'
    for g in both_sensitive_genes:
        gene_labels[g] = 'both'

    gene_info = pd.DataFrame({
        'Gene': [f'Gene_{i}' for i in range(D)],
        'Association': gene_labels
    })

    return X, metadata, gene_info