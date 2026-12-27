// The features used by MaxEnt. See maxent.h

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include "maxent.h"

namespace maxent {

Data Data::subset(const std::vector<size_t> &vars) const {
	Data out;
	for (size_t v : vars) {
		out.names.push_back(names[v]);
		out.categorical.push_back(categorical[v]);
		out.background.push_back(background[v]);
		out.presence.push_back(presence[v]);
		if (!test.empty()) out.test.push_back(test[v]);
	}
	out.backgroundBias = backgroundBias;
	out.presenceBias = presenceBias;
	return out;
}


bool Data::complete(size_t i) const {
	for (const dvec &v : presence) if (std::isnan(v[i])) return false;
	return true;
}


bool Data::allComplete() const {
	for (size_t i=0; i<npres(); i++) if (!complete(i)) return false;
	return true;
}


// The (sorted) hash of the background records, to find records with the same data.
class RecordHash {
	public:
		RecordHash(const Data &d, JavaRandom &rng) : data(d), rnd(d.nvar()), hash(d.nback(), 0) {
			for (double &r : rnd) r = rng.nextDouble();
			// the bias is treated as another variable
			biased = !data.backgroundBias.empty();
			if (biased) biasrnd = rng.nextDouble();
			for (size_t j=0; j<rnd.size(); j++) {
				for (size_t i=0; i<hash.size(); i++) hash[i] += rnd[j] * data.background[j][i];
			}
			if (biased) {
				for (size_t i=0; i<hash.size(); i++) hash[i] += biasrnd * data.backgroundBias[i];
			}
			std::sort(hash.begin(), hash.end());
		}
		// Is there a background record with the same data as this presence? If not, it can be added
		bool find(size_t i, bool add) {
			double r = 0;
			for (size_t j=0; j<rnd.size(); j++) {
				if (!std::isnan(data.presence[j][i])) r += rnd[j] * data.presence[j][i];
			}
			if (biased) r += biasrnd * data.presenceBias[i];
			bool found = std::binary_search(hash.begin(), hash.end(), r);
			if (add && !found) hash.insert(std::upper_bound(hash.begin(), hash.end(), r), r);
			return found;
		}
	private:
		const Data &data;
		dvec rnd, hash;
		bool biased;
		double biasrnd=0;
};


void Data::fillMissing(bool all) {
	JavaRandom rng(0);
	RecordHash hash(*this, rng);
	toAdd.clear();
	for (size_t i=0; i<npres(); i++) {
		if (all || !hash.find(i, false)) toAdd.push_back(i);
	}
	for (dvec &v : presence) {
		dvec values;
		for (size_t i : toAdd) if (!std::isnan(v[i])) values.push_back(v[i]);
		if (values.empty()) continue;
		for (size_t i : toAdd) {
			if (std::isnan(v[i])) v[i] = values[rng.nextInt((int)values.size())];
		}
	}
}


// Estimate how precisely the variable was recorded, from the significant digits.
// Values that are closer to each other than that do not get their own knot. QUIRK 5
static double precision(double f) {
	f = std::fabs(f);
	double firstSig = std::floor(std::log(f) / std::log(10.0));
	double currentPower = std::pow(10.0, firstSig);
	int lastTwoDigits = 0;
	for (int i=1; i<=6; i++) {
		double q = f / currentPower;
		// as a cast to int in Java
		int currentDigit = std::isnan(q) ? 0 : (q >= 2147483647.0 ? 2147483647 : (int)q);
		lastTwoDigits = (int)(((long long)lastTwoDigits * 10 + currentDigit) % 100);
		if (i >= 2) {
			if (lastTwoDigits == 0 || lastTwoDigits == 1 || lastTwoDigits == 99 || lastTwoDigits == 98) {
				return currentPower * 50.0;
			}
		}
		f = f - currentDigit * currentPower;
		currentPower = currentPower / 10.0;
	}
	return currentPower * 5.0;
}


// The middle and half-width of the confidence interval for the mean of a feature.
static void setInterval(double avg, double std, size_t n, double beta, const InverseBias &bias, double &mid, double &dev) {
	double low  = avg - beta / std::sqrt((double)n) * std;
	double high = avg + beta / std::sqrt((double)n) * std;
	if (!bias.samples.empty()) {
		double w = beta / std::sqrt((double)bias.n) * bias.std;
		if (bias.avg - w <= 0) {
			throw std::runtime_error("the bias of the presence records is too variable to debias the averages");
		}
		low = low / (bias.avg + w);
		high = high / (bias.avg - w);
	}
	mid = 0.5 * (low + high);
	dev = 0.5 * (high - low);
}


double Generator::eval(double d, size_t i) const {
	if (hinge) {
		return (d > thr[i]) ? (d - thr[i]) / (maxVal - thr[i]) : 0.0;
	}
	return (d > thr[i]) ? 1.0 : 0.0;
}


void Generator::initialize(double minDeviation, const InverseBias &bias, const Fix &fix) {

	int np = (int)points.size();
	sorted.resize(np);
	for (int i=0; i<np; i++) sorted[i] = i;
	for (size_t i=0; i<samples.size(); i++) {
		if (!std::isnan(samples[i])) sorted.push_back(-(int)i-1);
	}
	int nv = (int)sorted.size();
	int ns = nv - np;
	std::stable_sort(sorted.begin(), sorted.end(), [this](int a, int b) { return value(a) < value(b); });

	double prec = std::numeric_limits<double>::infinity();
	for (int i : sorted) {
		// the precision of zero is zero
		if (fix[5] && value(i) == 0) continue;
		prec = std::min(prec, precision(value(i)));
	}

	maxVal = value(sorted[nv-1]);
	double lastVal = value(sorted[0]);
	valToThr.assign(nv, -1);
	for (int i=0; i<nv; i++) {
		double val = value(sorted[i]);
		if (val - lastVal > prec) {
			valToThr[i] = (int)thr.size();
			thr.push_back((val + lastVal) / 2.0);
			lastVal = val;
		}
	}

	int nthr = (int)thr.size();
	exported.assign(nthr, nullptr);
	sampleExpectation.assign(nthr, 0);
	sampleDeviation.assign(nthr, 0);
	expectation.assign(nthr, 0);

	first = 0;
	last = nthr;
	if (!hinge) {
		// only use thresholds within the range of the presences
		double smin = std::numeric_limits<double>::infinity();
		double smax = -smin;
		for (double d : samples) {
			if (std::isnan(d)) continue;
			smin = std::min(smin, d);
			smax = std::max(smax, d);
		}
		int i;
		for (i=0; i<nthr; i++) if (smin <= thr[i]) break;
		first = i;
		for (i=nthr; i>0; i--) if (smax > thr[i-1]) break;
		last = i;
	}

	// with a weight w (1/bias; normally 1): sums of wx, (wx)^2, w, w^2 and w^2 x
	double sum1=0, sum2=0, n=ns, wsum=0, wsum2=0, w2sum1=0;
	double half = bias.max / 2;
	for (int i=nv-1; i>=0; i--) {
		if (sorted[i] < 0) {
			double w = bias.sample(-sorted[i]-1);
			double val = hinge ? value(sorted[i]) * w : w;
			sum1 += val;
			sum2 += val * val;
			wsum += w;
			wsum2 += w * w;
			w2sum1 += val * w;
		}
		int k = valToThr[i];
		if (k < first || k >= last) continue;
		double avg, std = half;
		if (hinge) {
			double t = thr[k];
			double csum1 = (sum1 - t * wsum) / (maxVal - t);
			// QUIRK 22: the sum of wx is used instead of that of w^2 x; these are the same without bias
			double csum2 = (sum2 - 2 * (fix[22] ? w2sum1 : sum1) * t + t * t * wsum2) / (maxVal - t) / (maxVal - t);
			avg = csum1 / n;
			if (ns > 1) {
				std = (csum2 < n * avg * avg) ? 0.0 : std::sqrt((csum2 - n * avg * avg) / (n - 1));
				std = std::min(std, half);
				// QUIRK 7: there is a minimum for hinge features, but not for the other features
				std = std::max(std, bias.max / std::sqrt(n));
			}
		} else {
			avg = sum1 / n;
			if (ns > 1) {
				std = (sum2 < n * avg * avg) ? 0.0 : std::sqrt((sum2 - n * avg * avg) / (n - 1));
				std = std::min(std, half);
			}
		}
		setInterval(avg, std, ns, beta, bias, sampleExpectation[k], sampleDeviation[k]);
		sampleDeviation[k] = std::max(sampleDeviation[k], minDeviation);
	}
}


void Generator::updateExpectations(const dvec &density, double densityNormalizer) {
	double sum=0, wsum=0;
	for (int i=(int)sorted.size()-1; i>=0; i--) {
		int j = sorted[i];
		if (j >= 0) {
			if (hinge) sum += points[j] * density[j];
			wsum += density[j];
		}
		int k = valToThr[i];
		if (k >= first && k < last) {
			if (hinge) {
				expectation[k] = (sum - thr[k] * wsum) / densityNormalizer / (maxVal - thr[k]);
			} else {
				expectation[k] = wsum / densityNormalizer;
			}
		}
	}
	for (int k=first; k<last; k++) {
		if (exported[k]) exported[k]->expectation = expectation[k];
	}
}


std::unique_ptr<Feature> Generator::make(size_t i) const {
	std::unique_ptr<Feature> f(new Feature);
	f->type = hinge ? HINGE : THRESHOLD;
	f->name = name;
	f->vars = {var};
	f->reverse = reverse;
	f->generated = true;
	f->min = thr[i];
	f->max = hinge ? maxVal : 1.0;
	f->beta = beta;
	f->points.reserve(points.size());
	for (double d : points) f->points.push_back(eval(d, i));
	for (double d : samples) f->samples.push_back(eval(d, i));
	for (double d : test) f->test.push_back(eval(d, i));
	f->sampleExpectation = sampleExpectation[i];
	f->sampleDeviation = sampleDeviation[i];
	f->expectation = expectation[i];
	return f;
}


// ---- the parts of Model that deal with making features ----

Model::Model(const Data &d, const Params &p, std::function<void()> interrupt) : data(d), par(p), interrupt(interrupt) {
	if (data.npres() == 0) throw std::runtime_error("there are no presence records");
	if (data.nback() == 0) throw std::runtime_error("there are no background records");
	minDeviation *= par.betamultiplier;
	addPresences();
	setBias();
	setBetas();
	makeFeatures();
	setSampleExpectations();
}


// Add presences to the background if their combination of values does not occur there
void Model::addPresences() {
	points = data.background;
	pointBias = data.backgroundBias;
	npoints = data.nback();
	if (!(par.addsamples || par.addallsamples)) return;

	// Records are compared with a hash
	JavaRandom rng(0);
	RecordHash hash(data, rng);
	added = data.toAdd;
	for (size_t i=0; i<data.npres() && data.toAdd.empty(); i++) {
		// QUIRK 21: Java fills in the missing values (see Data::fillMissing). Without that, these are not added
		if (!data.complete(i)) continue;
		// QUIRK 8: presences are not compared with each other
		bool found = hash.find(i, par.fix[8]);
		if (par.addallsamples || !found) added.push_back(i);
	}
	for (size_t j=0; j<data.nvar(); j++) {
		for (size_t i : added) points[j].push_back(data.presence[j][i]);
	}
	if (!pointBias.empty()) {
		for (size_t i : added) pointBias.push_back(data.presenceBias[i]);
	}
	npoints += added.size();
}


void Model::setBias() {
	if (par.bias == NO_BIAS) return;
	if (pointBias.size() != npoints || data.presenceBias.size() != data.npres()) {
		throw std::runtime_error("the bias has the wrong length");
	}
	for (const dvec *v : std::vector<const dvec*>{&pointBias, &data.presenceBias}) {
		for (double d : *v) if (!(d > 0)) throw std::runtime_error("the bias must be positive");
	}
	if (par.bias == FACTOR_OUT) {
		biasDist = pointBias;
		double mx = *std::max_element(biasDist.begin(), biasDist.end());
		for (double &d : biasDist) d /= mx;
	} else {
		InverseBias &b = inverseBias;
		double sum=0, sum2=0, mn=std::numeric_limits<double>::infinity();
		b.max = 0;
		for (double d : pointBias) {
			mn = std::min(mn, 1/d);
			b.max = std::max(b.max, 1/d);
		}
		for (double d : data.presenceBias) {
			b.samples.push_back(1/d);
			sum += 1/d;
			sum2 += (1/d) * (1/d);
		}
		b.n = b.samples.size();
		double n = (double)b.n;
		b.avg = sum / n;
		b.std = 0.5 * (b.max - mn);
		if (b.n > 1) {
			double s = (sum2 < n * b.avg * b.avg) ? 0.0 : std::sqrt((sum2 - n * b.avg * b.avg) / (n - 1));
			b.std = std::min(s, b.std);
		}
	}
}


static double interpolate(const std::vector<int> &x, const dvec &y, int xx) {
	size_t i;
	for (i=0; i<x.size(); i++) if (xx <= x[i]) break;
	if (i == 0) return y[0];
	if (i == x.size()) return y[i-1];
	return y[i-1] + (y[i] - y[i-1]) * (xx - x[i-1]) / (x[i] - x[i-1]);
}


// the amount of regularization for each type of feature
void Model::setBetas() {
	int n = (int)data.npres();
	bool all = !par.autofeature;
	if (par.product && (all || n >= par.lq2lqpt)) {
		beta_lqp = interpolate({0, 10, 17, 30, 100}, {2.6, 1.6, 0.9, 0.55, 0.05}, n);
	} else if (par.quadratic && (all || n >= par.l2lq)) {
		beta_lqp = interpolate({0, 10, 17, 30, 100}, {1.3, 0.8, 0.5, 0.25, 0.05}, n);
	} else {
		beta_lqp = interpolate({10, 30, 100}, {1.0, 0.2, 0.05}, n);
	}
	beta_thr = interpolate({0, 100}, {2.0, 1.0}, n);
	beta_hge = 0.5;
	if (par.dosqrtcat) {
		beta_cat = std::sqrt(beta_lqp * interpolate({10, 17, 30}, {0.2, 0.1, 0.05}, n));
	} else {
		beta_cat = interpolate({0, 10, 17}, {0.65, 0.5, 0.25}, n);
	}
	if (par.beta_categorical >= 0) beta_cat = par.beta_categorical;
	if (par.beta_threshold >= 0) beta_thr = par.beta_threshold;
	if (par.beta_hinge >= 0) beta_hge = par.beta_hinge;
	if (par.beta_lqp >= 0) beta_lqp = par.beta_lqp;
}


static void clamp(dvec &v, double min, double max) {
	for (double &d : v) d = std::min(std::max(d, min), max);
}


void Model::makeFeature(FeatureType type, const std::vector<size_t> &vars, const std::string &name,
		const std::vector<dvec> &p, const std::vector<dvec> &s, const std::vector<dvec> &t) {

	std::unique_ptr<Feature> f(new Feature);
	f->type = type;
	f->vars = vars;
	f->name = name;
	size_t a = vars[0], b = vars.back();
	auto compute = [&](const std::vector<dvec> &from, dvec &to) {
		if (from.empty()) return;
		to = from[a];
		if (type == POLYHEDRAL) {
			for (double &d : to) d = (d - d * d) / 4.0;
		} else if (type != LINEAR) {
			for (size_t i=0; i<to.size(); i++) to[i] *= from[b][i];
		}
	};
	compute(p, f->points);
	compute(s, f->samples);
	compute(t, f->test);
	f->min = *std::min_element(f->points.begin(), f->points.end());
	f->max = *std::max_element(f->points.begin(), f->points.end());
	if (par.doclamp) {
		clamp(f->samples, f->min, f->max);
		clamp(f->test, f->min, f->max);
	}
	double scale = f->max - f->min;
	if (scale == 0) scale = 1;
	for (double &d : f->points) d = (d - f->min) / scale;
	for (double &d : f->samples) d = (d - f->min) / scale;
	for (double &d : f->test) d = (d - f->min) / scale;
	f->beta = beta_lqp * par.betamultiplier;
	auto it = par.featurebeta.find(name);
	if (it != par.featurebeta.end()) f->beta = it->second;
	features.push_back(std::move(f));
}


void Model::makeFeatures() {

	int n = (int)data.npres();
	bool all = !par.autofeature;
	bool square = par.quadratic && (all || n >= par.l2lq);
	bool product = par.product && (all || n >= par.lq2lqpt);
	bool threshold = par.threshold && (all || n >= par.lq2lqpt);
	bool hinge = par.hinge && (all || n >= par.hingethr);

	std::vector<size_t> cont;
	size_t nactive = 0;
	for (size_t v=0; v<data.nvar(); v++) {
		if (!data.categorical[v]) {
			cont.push_back(v);
			continue;
		}
		dvec cats = points[v];
		std::sort(cats.begin(), cats.end());
		cats.erase(std::unique(cats.begin(), cats.end()), cats.end());
		for (size_t i=0; i<cats.size(); i++) {
			float target = (float)cats[i];
			std::unique_ptr<Feature> f(new Feature);
			f->type = BINARY;
			f->vars = {v};
			f->name = "(" + data.names[v] + "=" + to_string_java(target) + ")";
			f->firstCategory = (i == 0);
			for (double d : points[v]) f->points.push_back(d == target);
			for (double d : data.presence[v]) f->samples.push_back(std::isnan(d) ? d : (d == target));
			if (data.ntest() > 0) {
				for (double d : data.test[v]) f->test.push_back(d == target);
			}
			f->beta = beta_cat * par.betamultiplier;
			features.push_back(std::move(f));
			nactive++;
		}
	}

	std::vector<dvec> smp = data.presence, tst = data.test;
	std::vector<bool> constant(data.nvar(), false);
	for (size_t v : cont) {
		double mn = *std::min_element(points[v].begin(), points[v].end());
		double mx = *std::max_element(points[v].begin(), points[v].end());
		constant[v] = (mn == mx);
		if (par.doclamp) {
			clamp(smp[v], mn, mx);
			if (!tst.empty()) clamp(tst[v], mn, mx);
		}
	}

	// linear features are always made because they are needed for clamping
	for (size_t v : cont) {
		makeFeature(LINEAR, {v}, data.names[v], points, smp, tst);
		features.back()->active = par.linear;
		nactive += par.linear;
	}
	if (square) {
		for (size_t v : cont) {
			makeFeature(SQUARE, {v}, data.names[v] + "^2", points, smp, tst);
			if (par.polyhedral) makeFeature(POLYHEDRAL, {v}, data.names[v] + "^p", points, smp, tst);
		}
		nactive += cont.size();
	}
	if (product) {
		for (size_t i=0; i<cont.size(); i++) {
			for (size_t j=i+1; j<cont.size(); j++) {
				if (constant[cont[i]] || constant[cont[j]]) continue;
				makeFeature(PRODUCT, {cont[i], cont[j]}, data.names[cont[i]] + "*" + data.names[cont[j]], points, smp, tst);
				nactive++;
			}
		}
	}

	auto addGenerator = [&](bool ishinge, size_t v, bool reverse) {
		std::unique_ptr<Generator> g(new Generator);
		g->hinge = ishinge;
		g->reverse = reverse;
		g->name = data.names[v];
		g->var = v;
		g->beta = (ishinge ? beta_hge : beta_thr) * par.betamultiplier;
		g->points = points[v];
		g->samples = smp[v];
		if (!tst.empty()) g->test = tst[v];
		if (reverse) {
			for (double &d : g->points) d = -d;
			for (double &d : g->samples) d = -d;
			for (double &d : g->test) d = -d;
		}
		g->initialize(minDeviation, inverseBias, par.fix);
		generators.push_back(std::move(g));
		nactive++;
	};
	if (threshold) {
		for (size_t v : cont) addGenerator(false, v, false);
	}
	if (hinge) {
		for (size_t v : cont) {
			addGenerator(true, v, false);
			addGenerator(true, v, true);
		}
	}
	if (nactive == 0) throw no_features();
}


// the means of the features for the presences, and the regularization
void Model::setSampleExpectations() {
	const InverseBias &bias = inverseBias;
	for (auto &f : features) {
		double mn, mx, avg=0, std=0;
		if (bias.samples.empty()) {
			mn = *std::min_element(f->points.begin(), f->points.end());
			mx = *std::max_element(f->points.begin(), f->points.end());
		} else {
			mn = mx = f->points[0] / pointBias[0];
			for (size_t i=1; i<npoints; i++) {
				double d = f->points[i] / pointBias[i];
				mn = std::min(mn, d);
				mx = std::max(mx, d);
			}
		}
		size_t cnt = 0;
		for (size_t i=0; i<f->samples.size(); i++) {
			double d = f->samples[i];
			if (std::isnan(d)) continue;
			d *= bias.sample(i);
			avg += d;
			std += d * d;
			cnt++;
		}
		if (cnt == 0) throw std::runtime_error("there are no presence records with a value for " + f->name);
		double n = (double)cnt;
		double maxstd = 0.5 * (mx - mn);
		if (n == 1) {
			std = maxstd;
		} else {
			avg /= n;
			std = (std < n * avg * avg) ? 0.0 : std::sqrt((std - n * avg * avg) / (n - 1));
			std = std::min(std, maxstd);
		}
		setInterval(avg, std, cnt, f->beta, bias, f->sampleExpectation, f->sampleDeviation);
		if (f->sampleDeviation < minDeviation) {
			if (f->type == BINARY && f->sampleExpectation == 1) {
				f->sampleDeviation = 1 / (2 * n);
			} else {
				f->sampleDeviation = minDeviation;
			}
		}
	}
}

}
