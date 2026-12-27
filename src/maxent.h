// C++ translation of the numerical core of MaxEnt 3.4.4 (https://github.com/mrmaxent/Maxent)
//
// The original Java code has this license:
//
//   Copyright (c) 2016 Steven Phillips, Miro Dudik and Rob Schapire
//
//   Permission is hereby granted, free of charge, to any person obtaining a copy
//   of this software and associated documentation files (the "Software"), to deal
//   in the Software without restriction, including without limitation the rights
//   to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
//   copies of the Software, and to permit persons to whom the Software is
//   furnished to do so, subject to the following conditions:
//
//   The above copyright notice and this permission notice shall be included in all
//   copies or substantial portions of the Software.
//
//   THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
//   IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
//   FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
//   AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
//   LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
//   OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
//   SOFTWARE.
//
// Without fixes, this is a faithful translation. It takes the same steps, in the same order, as the Java 
// code, because a model fit normally stops at the maximum number of iterations, before it has converged,
// such that the result depends on the steps taken. Comments with "QUIRK n" refer to the numbered
// items in maxent_quirks.md. Some of these can be fixed, see "Fix" below.

#ifndef PREDICTS_MAXENT_H
#define PREDICTS_MAXENT_H

#include <functional>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace maxent {

typedef std::vector<double> dvec;

struct no_features : public std::runtime_error {
	no_features() : std::runtime_error("no features available: select more feature types or deselect auto features") {}
};

// ---- java_util.cpp: things that must behave as they do in Java ----

// java.util.Random
class JavaRandom {
	public:
		JavaRandom(long long seed);
		double nextDouble();
		int nextInt(int n);
	private:
		unsigned long long state;
		int next(int bits);
};

// density.DoubleIndexSort; not stable, so the order of ties matters
std::vector<int> index_sort(const dvec &v);
// Double.toString and Float.toString
std::string to_string_java(double x);
std::string to_string_java(float x);
// NumberFormat with a maximum number of decimals (trailing zeros are removed)
std::string format_decimals(double x, int decimals);
// NumberFormat with a fixed number of decimals
std::string format_fixed(double x, int decimals);
// DecimalFormat("#.###E0"), with "digits" decimals
std::string format_scientific(double x, int digits);


// ---- the data and the settings ----

// The quirks to fix, by their number. The selection is made in R (.mx_fixes in maxent_cpp.R)
class Fix {
	public:
		void add(int i) { if (i > 0 && i < size) fixed[i] = true; }
		bool operator[](int i) const { return fixed[i]; }
	private:
		static const int size = 24;
		bool fixed[size] = {false};
};

struct Data {
	std::vector<std::string> names;
	std::vector<bool> categorical;
	// first index is the variable, second index is the record
	// presence records may have missing values (NaN) if "allowpartialdata" is used
	std::vector<dvec> background, presence, test;
	// the sampling bias; empty if there is none
	dvec backgroundBias, presenceBias;
	size_t nvar() const { return names.size(); }
	size_t npres() const { return presence.empty() ? 0 : presence[0].size(); }
	size_t nback() const { return background.empty() ? 0 : background[0].size(); }
	size_t ntest() const { return test.empty() ? 0 : test[0].size(); }
	Data subset(const std::vector<size_t> &vars) const;
	// does this presence record have a value for all variables?
	bool complete(size_t i) const;
	bool allComplete() const;
	// QUIRK 21: replace missing values of the presences that are added to the background ("toAdd")
	void fillMissing(bool all);
	std::vector<size_t> toAdd;
};

// What to do with the sampling bias. FACTOR_OUT: multiply the density with the bias when fitting the model.
// DEBIAS_AVERAGES: divide the values for the presences by the bias. The numbers are from Java (Layer.java)
enum BiasType { NO_BIAS=0, FACTOR_OUT=3, DEBIAS_AVERAGES=7 };

struct Params {
	bool linear=true, quadratic=true, product=true, threshold=false, hinge=true, polyhedral=false, autofeature=true;
	bool doclamp=true, addsamples=true, addallsamples=false, dosqrtcat=false, logistic=false;
	int lq2lqpt=80, l2lq=10, hingethr=15, maxiter=500, parallelfreq=30;
	double betamultiplier=1, convergence=0.00001, prevalence=0.5;
	double beta_threshold=-1, beta_categorical=-1, beta_lqp=-1, beta_hinge=-1;
	std::map<std::string, double> featurebeta;
	BiasType bias=NO_BIAS;
	Fix fix;
};


// ---- features ----

enum FeatureType { BINARY, LINEAR, SQUARE, POLYHEDRAL, PRODUCT, THRESHOLD, HINGE };

// The average, standard deviation and maximum of 1/bias. The confidence interval for the mean of a feature
// is divided by that of 1/bias. The values are all 1 if this is not used
struct InverseBias {
	double avg=1, std=0, max=1;
	size_t n=1;
	dvec samples; // 1/bias for the presences, empty if this is not used
	double sample(size_t i) const { return samples.empty() ? 1.0 : samples[i]; }
};


struct Feature {
	FeatureType type;
	std::string name;
	std::vector<size_t> vars;
	// values for the points (background and added presences), presences and test data
	dvec points, samples, test;
	double min=0, max=1, beta=0;
	double lambda=0, previousLambda=0, contribution=0, previousContribution=0;
	double sampleExpectation=0, sampleDeviation=0, expectation=0;
	int lastChange=-1, lastExpectationUpdate=-1;
	bool active=true, generated=false, firstCategory=false, reverse=false;
	bool isBinary() const { return (type == BINARY) || (type == THRESHOLD); }
};

// Has all the possible threshold or hinge features for a variable (SortedFeatureGenerator in Java).
// A feature is only created (exported) when it is first used.
struct Generator {
	bool hinge, reverse;
	std::string name;
	size_t var;
	double beta;
	dvec points, samples, test;
	std::vector<int> sorted;      // record numbers; for samples -i-1
	std::vector<int> valToThr;
	dvec thr, sampleExpectation, sampleDeviation, expectation;
	std::vector<Feature*> exported;
	int first=0, last=0;
	double maxVal=0;
	double value(int i) const { return (i < 0) ? samples[-i-1] : points[i]; }
	double eval(double d, size_t i) const;
	void initialize(double minDeviation, const InverseBias &bias, const Fix &fix);
	void updateExpectations(const dvec &density, double densityNormalizer);
	std::unique_ptr<Feature> make(size_t i) const;
};


// ---- the model (FeaturedSpace and Sequential in Java) ----

class Model {
	public:
		Model(const Data &d, const Params &p, std::function<void()> interrupt);
		void fit();

		double gain=0, unregularizedGain=0, entropy=0, densityNormalizer=0, linearPredictorNormalizer=0;
		int iterations=0;
		size_t npoints=0;
		double beta_lqp=0, beta_thr=0, beta_cat=0, beta_hge=0;

		std::vector<std::string> lambdas() const;
		std::vector<std::string> featureTypes() const;
		dvec contributions() const;
		dvec weights() const; // raw predictions for the points
		double density(const Feature &f) const;
		dvec sampleDensity(bool test) const;
		dvec pointDensity() const;
		double prevalence() const;
		double testGain() const;
		double occurrenceProbability(double raw) const;
		std::vector<dvec> points; // background with the added presences, by variable
		dvec pointBias; // the bias for these points
		std::vector<size_t> added; // the presences that were added to the background

	private:
		const Data &data;
		const Params &par;
		std::function<void()> interrupt;
		std::vector<std::unique_ptr<Feature>> features;
		std::vector<std::unique_ptr<Generator>> generators;
		dvec dens, linpred;
		dvec biasDist; // scaled bias, empty if this is not used
		InverseBias inverseBias;
		double reg=0, oldLoss=0, minDeviation=0.001;
		int iteration=0;

		void addPresences();
		void setBias();
		void setBetas();
		void makeFeatures();
		void makeFeature(FeatureType type, const std::vector<size_t> &vars, const std::string &name,
			const std::vector<dvec> &p, const std::vector<dvec> &s, const std::vector<dvec> &t);
		void setSampleExpectations();

		void setDensity(const std::vector<Feature*> &update);
		double l1reg() const;
		double loss() const;
		double goodAlpha(double N1, double W1, double lambda, double beta) const;
		double deltaLossBound(double N1, double W1, double lambda, double beta) const;
		double deltaLossBound(const Feature &f) const;
		double deriv(const Feature &f) const;
		double reduceAlpha(double alpha) const;
		double newLossChange(const Feature &f, double alpha) const;
		double searchAlpha(const Feature &f, double alpha) const;
		double newtonStep(const Feature &f) const;
		double newtonStep(const dvec &u);
		Feature* bestFeature();
		std::vector<Feature*> featuresToUpdate() const;
		double increaseLambda(Feature &f, double alpha, const std::vector<Feature*> &update);
		double increaseLambda(const dvec &alpha, const std::vector<Feature*> &update);
		double sequentialUpdate(Feature &f);
		double parallelUpdate();
};


// ---- prediction (Project in Java) ----

struct PredictOptions {
	enum Format { RAW, LOGISTIC, CLOGLOG };
	Format format=CLOGLOG;
	bool doclamp=true, extrapolate=true, minclamping=false, fade=false, exponent=false;
	double prevalence=0.5;
	Fix fix;
};

class Predictor {
	public:
		Predictor(const std::vector<std::string> &lambdas, const std::vector<std::string> &names);
		double predict(std::vector<double> x, const PredictOptions &opt) const;
	private:
		struct Term {
			FeatureType type;
			size_t v1, v2;
			bool reverse, clamp1, clamp2;
			double lambda, min, max, value;
		};
		struct Range { size_t var; double min, max; };
		std::vector<Term> terms;
		std::vector<Range> ranges;
		std::vector<int> rangeIndex;
		double lpn=0, dn=1, entropy=-1;
		double base(const std::vector<double> &x, size_t v, bool clamp, bool single) const;
		double predict1(const std::vector<double> &x, const PredictOptions &opt, bool clamp) const;
};


// ---- model evaluation (parts of Runner, FeaturedSpace and PermutationImportance in Java) ----

struct AUC { double auc=0, sd=0, max=0; };
AUC getAUC(dvec presence, dvec background, const Fix &fix);

// the drop in AUC when the values of a variable are permuted, as a percentage
dvec permutationImportance(const Data &d, const std::vector<std::string> &lambdas, const PredictOptions &opt, std::function<void()> interrupt);

struct Threshold {
	std::string name;
	double threshold=-1, value=1, area=-1, trainomission=-1, testomission=-1, cumulative=-1, probability=-1, binomial=0;
	bool started=false;
};

struct Evaluation {
	std::vector<Threshold> thresholds;
	std::vector<std::string> omission;     // lines of the omission csv file
	std::vector<dvec> curve;               // cumulative, area, training omission, test omission
	std::vector<double> presenceRaw, testRaw, presenceCumulative, testCumulative;
	std::vector<double> backgroundRaw, backgroundCumulative;
};
Evaluation evaluate(const Model &m, const Data &d, const Params &p);

// indices of the training and test records
struct Split { std::vector<int> train, test; };
std::vector<Split> crossValidation(int n, int k, long long seed);
std::vector<Split> replicate(int n, int k, bool bootstrap, int testpercent, long long seed);
Split randomTest(int n, int testpercent, long long seed);

}
#endif
