import collections
from sklearn.mixture import GaussianMixture
import numpy as np
import scipy

# base coverage; adjust by ksize and readlen
def kmer_to_base_cov(kmer_cov, *, ksize, readlen):
    return kmer_cov * readlen / (readlen - ksize + 1)

### GMM Code.

def extract_peak_hashes(minhash, mean, std, *, nstd=3):
    items = minhash.hashes.items()
    new_mh = minhash.copy_and_clear()

    min_val = mean - std*nstd
    max_val = mean + std*nstd
    for h, a in items:
        if a >= min_val and a <= max_val:
            new_mh.add_hash_with_abundance(h, a)

    return new_mh


GMM_Peak = collections.namedtuple('GMM_Peak', ['idx', 'mean', 'weight', 'covariance'])

def select_gmm_range(values):
    # track abundance distribution, too
    counter = collections.Counter()

    for abund in values:
        counter[abund] += 1

    counts_dist = list(counter.items())
    sum_hist = sum(counter.values())
    max_range = max(counter.values())
    min_range = 0

    # find count that covers 95% of distribution.
    sofar = 0
    for k, v in sorted(counts_dist):
        sofar += v
        if sofar >= 0.99*sum_hist:
            max_range = 2*k
            break

    values = values[(values >= min_range) & (values <= max_range)]

    return values, min_range, max_range


def find_best_bic(values, *, verbose=False, max_n_components=5):
    # calculate best num components based on Bayesian Information Criterion score:
    bics = dict()
    for n_components in range(1, max_n_components+1):
        clf = GaussianMixture(n_components=n_components, covariance_type="spherical")
        labels = clf.fit(values).predict(values)
        bics[n_components] = round(float(clf.bic(values)), 2)

    bics = list(bics.items())
    bics.sort(key=lambda x: x[1])
    best_n = bics[0][0]
    if verbose:
        print('BICS:', best_n, bics)

    return best_n


def gmm_fit(values, num_components, *, verbose=False):
    clf = GaussianMixture(n_components=num_components, covariance_type="spherical")
    clf.fit(values)

    orig_peaks = []
    for i in range(num_components):
        mean = float(clf.means_[i][0])
        weight = float(clf.weights_[i])
        cov = float(clf.covariances_[i])
        peak = GMM_Peak(i, mean, weight, cov)
        orig_peaks.append(peak)

    # choose largest mean with weight above 0.1
    peaks = [ p for p in orig_peaks if p.weight >= 0.1]
    peaks.sort(key=lambda x: -x.mean)
    best_peak = peaks[0]

    if verbose:
        for peak in orig_peaks:
            ch = ''
            if peak == best_peak:
                ch = '*'
            print(f'{ch}{peak.idx}: {peak.mean:.1f} {peak.weight:.3f} {peak.covariance:.3f}')

    return best_peak


def fit_isect(ss, *, min_mean=15, min_values=100):
    # extract hash abundances into numpy array from sig.
    values = np.array(list(ss.minhash.hashes.values()))
    if len(values):
        values, min_range, max_range = select_gmm_range(values)
        values = values.reshape(-1, 1)
        mean = np.mean(values)

        best_peak = None
        if mean >= min_mean and len(values) >= min_values:
            best_n = find_best_bic(values)
            best_peak = gmm_fit(values, best_n)

        if best_peak:
            return best_peak.mean, best_peak.weight, np.sqrt(best_peak.covariance)

    return None, None, None

def coverage_curve(x, G, C):
    return G*(1 - np.exp(-C*x))

def do_covcurve_fit(contain_df, *, fn=coverage_curve, p0=None):
    "Fit to given function, which takes two parameters, G and C. Return fit values & params."

    if p0 is None:
        p0 = (max(contain_df['weighted_bp']), .001)

    popt, pcov = scipy.optimize.curve_fit(fn, contain_df['weighted_bp'], contain_df['intersect_bp'], p0)
    G, C = popt

    y = np.asarray(contain_df['weighted_bp'])
    yfit = coverage_curve(y, G, C)

    # residual sum of squares
    ss_res = np.sum((y - yfit) ** 2)
    # total sum of squares
    ss_tot = np.sum((y - np.mean(y)) ** 2)
    # r-squared
    r2 = 1 - (ss_res / ss_tot)

    return yfit, (G, C), r2


def covcurve_estimate_values(intersect_bp, weighted_bp, gsize, cexp):
    fit_breadth = intersect_bp / gsize
    fit_depth = weighted_bp / gsize
    curve_breadth = coverage_curve(weighted_bp, gsize, cexp) / gsize

    return fit_breadth, fit_depth, curve_breadth
