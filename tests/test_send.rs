use _rammappy::align::{Aligner, Index, Mapping, MappingBatch, QueryMappings};
use _rammappy::fasta::reader::FastxReader;
use _rammappy::fasta::record::Record;
use _rammappy::fasta::stream::SequenceStreamer;
use _rammappy::options::PyMapOptions;
use _rammappy::sketch::{Minimizer, Sketch, Sketcher};

#[test]
fn test_core_types_are_send_and_sync() {
    fn assert_send_sync<T: Send + Sync>() {}

    assert_send_sync::<Index>();
    assert_send_sync::<Aligner>();
    assert_send_sync::<Mapping>();
    assert_send_sync::<MappingBatch>();
    assert_send_sync::<QueryMappings>();
    assert_send_sync::<Record>();
    assert_send_sync::<FastxReader>();
    assert_send_sync::<SequenceStreamer>();
    assert_send_sync::<PyMapOptions>();
    assert_send_sync::<Sketcher>();
    assert_send_sync::<Sketch>();
    assert_send_sync::<Minimizer>();
}
