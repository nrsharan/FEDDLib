#include <Tpetra_Core.hpp>

#include "feddlib/core/FEDDCore.hpp"
#include "feddlib/core/FE/Domain.hpp"
#include "feddlib/core/LinearAlgebra/MultiVector.hpp"
#include "feddlib/problems/abstract/TimeProblem.hpp"
#include "feddlib/problems/specific/LinElas.hpp"

/*!
 main of Newmark unit test

 @brief Newmark velocity and acceleration with a time step size that changes

 With beta = 1/6 and gamma = 1/2 (linear acceleration) Newmark's formulas are exact for
 u(t) = c t^3/6, u'(t) = c t^2/2, u''(t) = c t with any sequence of time step sizes. The test
 prescribes this displacement as the solution of the time steps and compares the velocity and the
 acceleration TimeProblem::updateSolutionNewmarkPreviousStep() computes at the start of the next
 time step. One time step is started twice, with another size and from the saved state, as adaptive
 time stepping does.
 */

typedef default_sc SC;
typedef default_lo LO;
typedef default_go GO;
typedef default_no NO;

using namespace FEDD;

int main(int argc, char *argv[]) {

    Tpetra::ScopeGuard tpetraScope (&argc, &argv);
    Teuchos::RCP<const Teuchos::Comm<int> > comm = Tpetra::getDefaultComm();
    bool verbose = comm->getRank() == 0;

    {
        TEUCHOS_TEST_FOR_EXCEPTION(comm->getSize() != 4, std::logic_error, "The test needs 4 processes.");
        std::vector<double> origin(2, 0.);
        Teuchos::RCP<Domain<SC,LO,GO,NO>> domain = Teuchos::rcp(new Domain<SC,LO,GO,NO>(origin, 1., 1., comm));
        domain->buildMesh(1, "Square", 2, "P1", 2, 4, 0);

        ParameterListPtr_Type parameterList = Teuchos::rcp(new Teuchos::ParameterList("Newmark"));
        parameterList->sublist("Parameter").set("Density", 1.);
        parameterList->sublist("Parameter").set("Poisson Ratio", 0.4);
        parameterList->sublist("Parameter").set("Mu", 3.);

        LinElas<SC,LO,GO,NO> linElas(domain, "P1", parameterList);
        linElas.initializeProblem();
        TimeProblem<SC,LO,GO,NO> timeProblem(linElas, comm);

        const double beta = 1. / 6.;
        const double gamma = 0.5;
        const double c = 7.;
        const std::vector<double> timeSteps = {0.1, 0.1, 0.05, 0.2, 0.02, 0.1};
        const int repeatedTimeStep = 3;

        double maxError = 0.;
        auto compare = [&](const std::string& name, BlockMultiVector<SC,LO,GO,NO>& computed, double exact, double time) {
            Teuchos::RCP<MultiVector<SC,LO,GO,NO>> difference = Teuchos::rcp(new MultiVector<SC,LO,GO,NO>(computed.getBlock(0)->getMap()));
            difference->putScalar(exact);
            difference->update(1., computed.getBlock(0), -1.);
            Teuchos::Array<SC> error(1);
            difference->normInf(error);
            maxError = std::max(maxError, error[0]);
            if (verbose)
                std::cout << " t = " << time << ": " << name << " " << exact << ", largest error " << error[0] << std::endl;
        };

        double time = 0.;
        timeProblem.getSolution()->putScalar(0.);
        for (int i = 0; i <= (int) timeSteps.size(); i++) {
            // The start of the time step from t to t + dt (the last one only computes the state at the end)
            double dt = i < (int) timeSteps.size() ? timeSteps[i] : 1.;
            if (i == repeatedTimeStep) { // a failed attempt with another size
                timeProblem.saveState();
                timeProblem.updateSolutionNewmarkPreviousStep(3. * dt, beta, gamma);
                timeProblem.getSolution()->putScalar(1000.);
                timeProblem.restoreState();
            }
            timeProblem.updateSolutionNewmarkPreviousStep(dt, beta, gamma);
            compare("velocity", *timeProblem.velocityPreviousTimesteps_[0], c * time * time / 2., time);
            compare("acceleration", *timeProblem.accelerationPreviousTimesteps_[0], c * time, time);

            // The solution of the time step
            time += dt;
            timeProblem.updateTime(time);
            timeProblem.getSolution()->putScalar(c * time * time * time / 6.);
        }

        TEUCHOS_TEST_FOR_EXCEPTION(!(maxError < 1.e-10), std::logic_error, "The Newmark velocity and acceleration are not exact: largest error " << maxError);
    }
    return (EXIT_SUCCESS);
}
