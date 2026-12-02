# before starting, you'll want to open docker and increase docker's default memory allotment:
# Settings > Resources > Memory; then increase memory to 100GB

# You'll also need to do a docker pull for the most recent version of qiime2
docker pull quay.io/qiime2/qiime2:2026.10

# Set working directory to YOURPATHHERE/beeMicrobes_saved/beeMicrobes_pipeline_output/merged/16s/final
cd /Users/nevincullen/University\ of\ Oregon\ Dropbox/Nevin\ Cullen/beeMicrobes_saved/beeMicrobes_pipeline_output/

# ignore the "bash: tab-qiime: no such file or directory", qiime can't find an irrelevant helper file
docker run -it --rm \
  -v "$(pwd)":/mnt/beeMicrobes_pipeline_output \
  quay.io/qiime2/qiime2:2026.10 \
  bash

cd ../mnt/beeMicrobes_pipeline_output/merged/16s/final

mkdir -p betaDivMetrics_bootstrapped

# generate core metrics from rarefactions averaged across 100 resamplings
# n = 100 resamplings is sufficient to get an averaged rarefied community according
#  to the q2-boots paper, Raspet et al., 2025: https://doi.org/10.12688/f1000research.156295.1

# generate rarefied, resampled bray-curtis dissimilarity
qiime boots beta \
  --i-table tablef4.qza \
  --p-metric braycurtis \
  --p-sampling-depth 3200 \
  --p-n 100 \
  --p-no-replacement \
  --p-average-method medoid \
  --p-random-seed 22 \
  --o-average-distance-matrix betaDivMetrics_bootstrapped/braycurtis_distance_matrix_rare3200.qza

# generate rarefied, resampled weighted unifrac dissimilarity
qiime boots beta \
  --i-table tablef4.qza \
  --i-phylogeny rooted-tree16s.qza \
  --p-metric weighted_unifrac \
  --p-sampling-depth 3200 \
  --p-n 100 \
  --p-no-replacement \
  --p-average-method medoid \
  --p-random-seed 22 \
  --o-average-distance-matrix betaDivMetrics_bootstrapped/weighted_unifrac_distance_matrix_rare3200.qza
