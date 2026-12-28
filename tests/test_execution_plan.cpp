#include "catchem_core_architecture_test_helpers.hpp"
#include "catchem_execution_plan.hpp"
#include <cassert>
#include <iostream>

class OptionalProcess : public catchem::test::RecordingProcess {
public:
    using RecordingProcess::RecordingProcess;
    catchem::ProcessContract get_contract() const override {
        return catchem::make_contract(get_name(), {{"UNRELATED",
                                                    "1",
                                                    {catchem::SemanticAxis::Column},
                                                    catchem::PersistencePolicy::Timestep,
                                                    catchem::FieldRequirement::Optional,
                                                    catchem::AccessIntent::Read,
                                                    catchem::ExecutionSpaceIntent::Host}});
    }
};

class InactiveRequiredProcess : public catchem::test::RecordingProcess {
public:
    using RecordingProcess::RecordingProcess;
    catchem::ProcessContract get_contract() const override {
        return catchem::make_contract(get_name(), {catchem::host_field_3d("NOT_BOUND", "1")});
    }
};

/** @brief Reads one field and publishes no product. */
class ReadingProcess : public catchem::test::RecordingProcess {
public:
    using RecordingProcess::RecordingProcess;
    catchem::ProcessContract get_contract() const override {
        return catchem::make_contract(get_name(), {catchem::host_field_3d("T", "K")});
    }
};

/** @brief Reads the same field and publishes one product whose freshness follows the values read. */
class PublishingProcess : public catchem::test::RecordingProcess {
public:
    using RecordingProcess::RecordingProcess;
    catchem::ProcessContract get_contract() const override {
        auto contract = catchem::make_contract(get_name(), {catchem::host_field_3d("T", "K")});
        contract.produced_products.push_back({"rate_x", "s-1", true});
        return contract;
    }
};

/**
 * @brief Publishing fingerprints a process's inputs only when it has a product, and reads them once.
 * @return The number of failed checks. Reported without assert, which a build with NDEBUG removes.
 */
int verify_publication_reads_inputs_only_for_products() {
    int failures = 0;
    const auto require = [&failures](bool condition, const char* what) {
        if (!condition) {
            std::cerr << "test_execution_plan: FAILED: " << what << '\n';
            ++failures;
        }
    };
    catchem::StateManager state(1, 1, 1);
    double temperature = 280.0;
    state.bind_field_3d("T", &temperature);
    std::vector<std::string> events;
    std::vector<std::shared_ptr<catchem::ProcessInterface>> processes{
        std::make_shared<ReadingProcess>("reader", events), std::make_shared<PublishingProcess>("publisher", events)};
    catchem::ExecutionPlan plan;
    plan.compile(processes, nullptr);
    require(!plan.validation().has_errors(), "the two-process schedule compiles");
    require(plan.input_fingerprint_passes() == 0, "no input is read before a publication");

    plan.publish_products(0, "mechanism", 7, 11, state);
    require(plan.input_fingerprint_passes() == 0, "a process without products reads no input to publish");

    plan.publish_products(1, "mechanism", 7, 11, state);
    require(plan.input_fingerprint_passes() == 1, "a process with a product reads its inputs once, not twice");
    const auto* provenance = plan.product_provenance("rate_x");
    require(provenance != nullptr && provenance->valid, "the product is published");
    const auto fields = plan.input_field_fingerprints(1, state);
    const auto fingerprint = plan.input_fingerprint(1, state);
    require(provenance != nullptr && provenance->input_field_fingerprints == fields,
            "the published per-field fingerprints are the inputs' own");
    require(provenance != nullptr && provenance->input_fingerprint == fingerprint,
            "the published fingerprint is the one input_fingerprint gives");
    require(plan.input_fingerprint(1, fields) == fingerprint, "the fingerprint combines the per-field ones");
    require(plan.product_is_current("rate_x", "mechanism", 7, 11, fingerprint), "the product is current");
    temperature += 1.0;
    require(!plan.product_is_current("rate_x", "mechanism", 7, 11, plan.input_fingerprint(1, state)),
            "a changed input makes the product stale");
    return failures;
}

int main() {
    catchem::StateManager state(2, 3, 1);
    std::vector<std::string> events;
    std::vector<std::shared_ptr<catchem::ProcessInterface>> processes{
        std::make_shared<OptionalProcess>("optional", events)};
    catchem::ExecutionPlan plan;
    plan.compile(processes, nullptr);
    // The registry may contain many factories, but only the processes selected
    // by this runtime instance's YAML are supplied to schedule compilation.
    auto inactive = std::make_shared<InactiveRequiredProcess>("inactive", events);
    (void)inactive;
    assert(plan.size() == 1);
    plan.prepare(0, state); // absent optional field must not fail
    return verify_publication_reads_inputs_only_for_products() == 0 ? 0 : 1;
}
