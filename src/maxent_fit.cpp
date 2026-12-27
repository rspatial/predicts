// Fit a MaxEnt model with sequential coordinate descent. See maxent.h
// (FeaturedSpace.java and Sequential.java)

#include <algorithm>
#include <cmath>
#include <limits>
#include "maxent.h"

namespace maxent {

static const double eps = 1e-6;


void Model::setDensity(const std::vector<Feature*> &update) {
	size_t nu = update.size();
	dvec sum(nu, 0.0);
	densityNormalizer = 0;
	for (size_t i=0; i<npoints; i++) {
		double d = std::exp(linpred[i] - linearPredictorNormalizer);
		if (!biasDist.empty()) d *= biasDist[i];
		dens[i] = d;
		for (size_t j=0; j<nu; j++) sum[j] += d * update[j]->points[i];
		densityNormalizer += d;
	}
	for (size_t j=0; j<nu; j++) update[j]->expectation = sum[j] / densityNormalizer;
	for (auto &g : generators) g->updateExpectations(dens, densityNormalizer);
}


double Model::l1reg() const {
	double out = 0;
	for (auto &f : features) out += std::fabs(f->lambda) * f->sampleDeviation;
	return out;
}


double Model::loss() const {
	double sum = 0;
	for (auto &f : features) sum += f->lambda * f->sampleExpectation;
	return -sum + linearPredictorNormalizer + std::log(densityNormalizer) + reg;
}


// The best step for a binary feature (N1 is the mean for the presences, W1 that of the model)
double Model::goodAlpha(double N1, double W1, double lambda, double beta) const {
	double W0 = 1 - W1;
	double N0 = 1 - N1;
	if (W0 < eps || W1 < eps) return 0;
	if (N1 - beta > eps) {
		double alpha = std::log((N1 - beta) * W0 / ((N0 + beta) * W1));
		if (alpha + lambda > 0) return alpha;
	}
	if (N0 - beta > eps) {
		double alpha = std::log((N1 + beta) * W0 / ((N0 - beta) * W1));
		if (alpha + lambda < 0) return alpha;
	}
	return -lambda;
}


double Model::deltaLossBound(double N1, double W1, double lambda, double beta) const {
	if (N1 == -1) return 0;
	double alpha = goodAlpha(N1, W1, lambda, beta);
	if (std::isinf(alpha)) return 0;
	double bound = -N1 * alpha + std::log((1 - W1) + W1 * std::exp(alpha))
		+ beta * (std::fabs(lambda + alpha) - std::fabs(lambda));
	return std::isnan(bound) ? 0 : bound;
}


double Model::deltaLossBound(const Feature &f) const {
	if (!f.active) return 0;
	return deltaLossBound(f.sampleExpectation, f.expectation, f.lambda, f.sampleDeviation);
}


double Model::deriv(const Feature &f) const {
	double d = f.expectation - f.sampleExpectation;
	double b = f.sampleDeviation;
	if (f.lambda > 0) return d + b;
	if (f.lambda < 0) return d - b;
	// QUIRK 1
	if (par.fix[1]) {
		if (d + b < 0) return d + b;
		if (d - b > 0) return d - b;
	} else {
		if (d + b > 0) return d + b;
		if (d - b < 0) return d - b;
	}
	return 0;
}


double Model::reduceAlpha(double alpha) const {
	if (iteration < 10) return alpha / 50;
	if (iteration < 20) return alpha / 10;
	if (iteration < 50) return alpha / 3;
	return alpha;
}


// what is the change in loss if f.lambda += alpha?
double Model::newLossChange(const Feature &f, double alpha) const {
	double Z = 0;
	for (size_t i=0; i<npoints; i++) Z += dens[i] * std::exp(alpha * f.points[i]);
	return -alpha * f.sampleExpectation + std::log(Z)
		+ (std::fabs(f.lambda + alpha) - std::fabs(f.lambda)) * f.sampleDeviation;
}


double Model::searchAlpha(const Feature &f, double alpha) const {
	if (alpha == 0) return 0;
	double current = newLossChange(f, alpha);
	double attempt;
	while (true) {
		attempt = newLossChange(f, alpha * 4);
		if (attempt >= current || !std::isfinite(attempt)) break;
		current = attempt;
		alpha *= 4;
	}
	attempt = newLossChange(f, alpha * 2);
	if (attempt < current && std::isfinite(attempt)) alpha *= 2;
	return alpha;
}


// Newton step for a single feature
double Model::newtonStep(const Feature &f) const {
	double uTY = f.expectation;
	double uTHu = 0;
	for (size_t i=0; i<npoints; i++) uTHu += dens[i] * f.points[i] * f.points[i];
	uTHu = uTHu / densityNormalizer - uTY * uTY;
	if (uTHu < eps * eps) return 0;
	double step = -deriv(f) / uTHu;
	if ((step + f.lambda) * f.lambda < 0) step = -f.lambda;
	return step;
}


// Newton step in direction u
double Model::newtonStep(const dvec &u) {
	size_t nf = features.size();
	std::vector<Feature*> h;
	dvec uu;
	for (size_t j=0; j<nf; j++) {
		if (u[j] != 0) {
			h.push_back(features[j].get());
			uu.push_back(u[j]);
		}
	}
	size_t nh = h.size();
	dvec sum(nh, 0.0);
	double uTHu=0, uTY=0;
	for (size_t i=0; i<npoints; i++) {
		double FTu = 0;
		for (size_t j=0; j<nh; j++) {
			double val = h[j]->points[i];
			FTu += uu[j] * val;
			sum[j] += dens[i] * val;
		}
		uTHu += dens[i] * FTu * FTu;
		uTY += dens[i] * FTu;
	}
	for (size_t j=0; j<nh; j++) {
		h[j]->expectation = sum[j] / densityNormalizer;
		h[j]->lastExpectationUpdate = iteration;
	}
	uTY = uTY / densityNormalizer;
	uTHu = uTHu / densityNormalizer - uTY * uTY;
	if (uTHu < eps * eps) return 0;

	double du = 0;
	for (size_t j=0; j<nf; j++) du += deriv(*features[j]) * u[j];
	double step = -du / uTHu;
	for (size_t j=0; j<nf; j++) {
		double lambda = features[j]->lambda;
		if ((step * u[j] + lambda) * lambda < 0) step = -lambda / u[j];
	}
	return step;
}


// The feature for which we expect the largest decrease in loss
Feature* Model::bestFeature() {
	double best = 1.0;
	Feature *out = nullptr;
	for (auto &f : features) {
		if (!f->active || f->generated) continue;
		double d = deltaLossBound(*f);
		if (d < best) {
			best = d;
			out = f.get();
		}
	}
	Generator *gen = nullptr;
	int k = -1;
	for (auto &g : generators) {
		for (int j=g->first; j<g->last; j++) {
			double lambda = g->exported[j] ? g->exported[j]->lambda : 0;
			double d = deltaLossBound(g->sampleExpectation[j], g->expectation[j], lambda, g->sampleDeviation[j]);
			if (d < best) {
				best = d;
				gen = g.get();
				k = j;
			}
		}
	}
	if (gen) {
		if (!gen->exported[k]) {
			features.push_back(gen->make(k));
			gen->exported[k] = features.back().get();
		}
		out = gen->exported[k];
	}
	return out;
}


// QUIRK 3: the expectations of the other features are out of date
std::vector<Feature*> Model::featuresToUpdate() const {
	const int updateCycle=20, recentChange=10;
	const size_t topSelect=5;
	size_t nf = features.size();
	std::vector<Feature*> out;
	std::vector<bool> used(nf, false);
	dvec bound(nf);
	for (size_t j=0; j<nf; j++) {
		Feature *f = features[j].get();
		if (f->active && !f->generated && (par.fix[3] || iteration < f->lastChange + recentChange
				|| ((int)(j % updateCycle) == iteration % updateCycle))) {
			out.push_back(f);
			used[j] = true;
		}
		bound[j] = deltaLossBound(*f);
	}
	std::vector<int> ord = index_sort(bound);
	for (size_t j=0; j<nf && j<topSelect; j++) {
		Feature *f = features[ord[j]].get();
		if (f->active && !f->generated && !used[ord[j]]) out.push_back(f);
	}
	return out;
}


double Model::increaseLambda(Feature &f, double alpha, const std::vector<Feature*> &update) {
	reg += (std::fabs(f.lambda + alpha) - std::fabs(f.lambda)) * f.sampleDeviation;
	if (alpha != 0) {
		f.lambda += alpha;
		for (size_t i=0; i<npoints; i++) {
			linpred[i] += alpha * f.points[i];
			if (i == 0 || linpred[i] > linearPredictorNormalizer) linearPredictorNormalizer = linpred[i];
		}
		setDensity(update);
	}
	for (Feature *u : update) u->lastExpectationUpdate = iteration;
	return loss();
}


double Model::increaseLambda(const dvec &alpha, const std::vector<Feature*> &update) {
	for (size_t j=0; j<features.size(); j++) {
		if (alpha[j] == 0) continue;
		features[j]->lambda += alpha[j];
		const dvec &p = features[j]->points;
		for (size_t i=0; i<npoints; i++) linpred[i] += alpha[j] * p[i];
	}
	linearPredictorNormalizer = *std::max_element(linpred.begin(), linpred.end());
	setDensity(update);
	for (Feature *u : update) u->lastExpectationUpdate = iteration;
	reg = l1reg();
	return loss();
}


// Change a single feature
double Model::sequentialUpdate(Feature &f) {
	double oldLambda = f.lambda;
	if (!f.generated && f.lastExpectationUpdate != iteration-1) {
		double sum = 0;
		for (size_t i=0; i<npoints; i++) sum += dens[i] * f.points[i];
		f.expectation = sum / densityNormalizer;
		f.lastExpectationUpdate = iteration;
	}
	f.lastChange = iteration;
	std::vector<Feature*> update = featuresToUpdate();
	double bound = deltaLossBound(f);
	double alpha, newLoss;
	if (f.isBinary()) {
		alpha = reduceAlpha(goodAlpha(f.sampleExpectation, f.expectation, f.lambda, f.sampleDeviation));
		newLoss = increaseLambda(f, alpha, update);
	} else {
		alpha = reduceAlpha(newtonStep(f));
		newLoss = increaseLambda(f, alpha, update);
		if (newLoss - oldLoss > bound) {
			// not good enough, undo and search
			increaseLambda(f, -alpha, {&f});
			alpha = searchAlpha(f, goodAlpha(f.sampleExpectation, f.expectation, f.lambda, f.sampleDeviation));
			alpha = reduceAlpha(alpha);
			newLoss = increaseLambda(f, alpha, update);
		}
	}
	if (alpha * oldLambda < 0) {
		f.contribution += (newLoss - oldLoss);
		if (f.contribution < 0) f.contribution = 0;
	} else {
		f.contribution += (oldLoss - newLoss);
	}
	return newLoss;
}


// Change all features that were changed since the previous parallel update, in the same direction
double Model::parallelUpdate() {
	size_t nf = features.size();
	dvec alpha(nf), delta(nf);
	for (size_t j=0; j<nf; j++) {
		Feature &f = *features[j];
		alpha[j] = (f.isBinary() || f.lambda == 0) ? 0 : f.lambda - f.previousLambda;
		f.previousLambda = f.lambda;
		delta[j] = std::max(0.0, f.contribution - f.previousContribution);
		f.previousContribution = f.contribution;
	}
	double step = newtonStep(alpha);
	for (size_t j=0; j<nf; j++) {
		double lambda = features[j]->lambda;
		alpha[j] *= step;
		if (alpha[j] != -lambda && std::fabs(alpha[j] + lambda) < eps) alpha[j] = -lambda;
	}
	double lossWas = loss();
	std::vector<Feature*> update = featuresToUpdate();
	double lossNow = increaseLambda(alpha, update);
	if (lossNow > lossWas) {
		for (double &a : alpha) a = -a;
		lossNow = increaseLambda(alpha, update);
	} else {
		double sum = 0;
		for (size_t j=0; j<nf; j++) if (alpha[j] != 0) sum += delta[j];
		if (sum > 0) {
			for (size_t j=0; j<nf; j++) {
				if (alpha[j] != 0) features[j]->contribution += (lossWas - lossNow) * delta[j] / sum;
			}
		}
	}
	return lossNow;
}


void Model::fit() {

	dens.assign(npoints, 0);
	linpred.assign(npoints, 0);
	std::vector<Feature*> update;
	for (auto &f : features) {
		if (f->active) update.push_back(f.get());
	}
	setDensity(update);
	for (auto &f : features) {
		if (f->isBinary() && f->sampleExpectation == 0) f->active = false;
	}

	// the number of points, or the sum of the scaled bias
	double size = (double)npoints;
	if (!biasDist.empty()) {
		size = 0;
		for (double d : biasDist) size += d;
	}

	reg = l1reg();
	double newLoss = loss();
	double previousLoss = std::numeric_limits<double>::infinity();
	double maxgain = 10000;
	const int testFrequency = 20;

	for (iteration=0; iteration < par.maxiter; iteration++) {
		interrupt();
		oldLoss = newLoss;
		if (iteration > 0 && par.parallelfreq > 0 && iteration % par.parallelfreq == 0) {
			newLoss = parallelUpdate();
		} else {
			Feature *f = bestFeature();
			if (!f) break;
			newLoss = sequentialUpdate(*f);
		}
		if (iteration == 0) {
			previousLoss = newLoss;
		} else if (iteration % testFrequency == 0) {
			// QUIRK 2: the loss is compared with that of 20 iterations ago (see .mx_fit in R)
			if (previousLoss - newLoss < par.convergence) break;
			if (std::log(size) - newLoss > maxgain) break;
			previousLoss = newLoss;
		}
	}
	iterations = iteration;
	gain = std::log(size) - loss();
	unregularizedGain = gain + l1reg();
	if (!biasDist.empty()) {
		// the bias is only used to fit the model
		biasDist.clear();
		setDensity({});
	}
	entropy = 0;
	for (double d : dens) {
		double p = d / densityNormalizer;
		if (p > 0) entropy -= p * std::log(p);
	}
}


// ---- results ----

std::vector<std::string> Model::lambdas() const {
	std::vector<std::string> out;
	bool written = false; // want at least one feature
	for (size_t i=0; i<features.size(); i++) {
		const Feature &f = *features[i];
		// linear features are needed for clamping
		if (f.lambda == 0 && (written || i+1 < features.size()) && f.type != LINEAR
			&& !(f.type == BINARY && f.firstCategory)) continue;
		written = true;
		std::string lambda = ", " + to_string_java(f.lambda) + ", ";
		std::string mn = to_string_java(f.min), mx = to_string_java(f.max);
		if (f.type == HINGE && f.reverse) {
			out.push_back("`" + f.name + lambda + to_string_java(-f.max) + ", " + to_string_java(-f.min));
		} else if (f.type == HINGE) {
			out.push_back("'" + f.name + lambda + mn + ", " + mx);
		} else if (f.type == THRESHOLD) {
			out.push_back("(" + mn + "<" + f.name + ")" + lambda + "0.0, 1.0");
		} else if (f.type == BINARY) {
			out.push_back(f.name + lambda + "0.0, 1.0");
		} else {
			out.push_back(f.name + lambda + mn + ", " + mx);
		}
	}
	out.push_back("linearPredictorNormalizer, " + to_string_java(linearPredictorNormalizer));
	out.push_back("densityNormalizer, " + to_string_java(densityNormalizer));
	out.push_back("numBackgroundPoints, " + std::to_string(npoints));
	out.push_back("entropy, " + to_string_java(entropy));
	return out;
}


std::vector<std::string> Model::featureTypes() const {
	std::vector<std::string> out;
	const std::vector<std::pair<FeatureType, std::string>> types =
		{{LINEAR, "linear"}, {SQUARE, "quadratic"}, {PRODUCT, "product"}, {BINARY, "categorical"}};
	for (auto &t : types) {
		for (auto &f : features) {
			if (f->type == t.first && f->active) {
				out.push_back(t.second);
				break;
			}
		}
	}
	bool h=false, t=false;
	for (auto &g : generators) (g->hinge ? h : t) = true;
	if (t) out.push_back("threshold");
	if (h) out.push_back("hinge");
	return out;
}


// percentage by variable
dvec Model::contributions() const {
	dvec out(data.nvar(), 0);
	double sum = 0;
	for (auto &f : features) {
		// QUIRK 20: the contribution of polyhedral features is ignored
		if (f->contribution <= 0 || (f->type == POLYHEDRAL && !par.fix[20])) continue;
		for (size_t v : f->vars) out[v] += f->contribution / f->vars.size();
	}
	for (double d : out) sum += d;
	for (double &d : out) d = (sum == 0) ? 0 : d * 100.0 / sum;
	return out;
}


dvec Model::weights() const {
	dvec out = dens;
	for (double &d : out) d /= densityNormalizer;
	return out;
}


dvec Model::pointDensity() const {
	dvec out(npoints, 0);
	for (auto &f : features) {
		if (f->lambda == 0) continue;
		for (size_t i=0; i<npoints; i++) out[i] += f->lambda * f->points[i];
	}
	for (double &d : out) d = std::exp(d - linearPredictorNormalizer);
	return out;
}


// NaN for presence records with missing values
dvec Model::sampleDensity(bool test) const {
	dvec out(test ? data.ntest() : data.npres(), 0);
	for (auto &f : features) {
		if (f->lambda == 0) continue;
		const dvec &v = test ? f->test : f->samples;
		for (size_t i=0; i<out.size(); i++) out[i] += f->lambda * v[i];
	}
	for (double &d : out) {
		// QUIRK 9: -1 is used to indicate missing data
		d = (d == -1 && !par.fix[9]) ? -1 : std::exp(d - linearPredictorNormalizer);
	}
	if (!test) {
		for (size_t i=0; i<out.size(); i++) if (!data.complete(i)) out[i] = std::numeric_limits<double>::quiet_NaN();
	}
	return out;
}


double Model::occurrenceProbability(double raw) const {
	double v = raw * std::exp(entropy);
	if (par.logistic) return par.prevalence * v / ((1 - par.prevalence) + par.prevalence * v);
	return 1 - std::exp(-v);
}


double Model::prevalence() const {
	double sum = 0;
	for (double d : dens) sum += occurrenceProbability(d / densityNormalizer);
	return sum / npoints;
}


double Model::testGain() const {
	double sum = 0;
	for (auto &f : features) {
		double s = 0;
		for (double d : f->test) s += d;
		sum += f->lambda * (s / f->test.size());
	}
	return std::log((double)npoints) - (-sum + linearPredictorNormalizer + std::log(densityNormalizer));
}

}
