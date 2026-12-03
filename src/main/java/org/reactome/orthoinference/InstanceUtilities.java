package org.reactome.orthoinference;

import java.io.IOException;
import java.lang.reflect.Method;
import java.util.*;
import java.util.stream.Collectors;

import org.apache.logging.log4j.LogManager;
import org.apache.logging.log4j.Logger;

import org.gk.model.ReactomeJavaConstants;
import org.json.simple.parser.ParseException;
import org.reactome.curation.model.SimpleInstance;
import org.reactome.server.graph.domain.model.DatabaseObject;
import org.reactome.server.graph.domain.model.PhysicalEntity;
import org.springframework.beans.factory.annotation.Qualifier;
import org.springframework.context.annotation.Bean;
import org.springframework.stereotype.Component;
import org.springframework.util.ReflectionUtils;
import org.springframework.util.StringUtils;

// GenerateInstance is meant to act as a catch-all for functions that are instance-oriented, such as creating, mocking,
// or identical-checking.
@Component
public class InstanceUtilities {

	private static final Logger logger = LogManager.getLogger();

	private final long DISEASE_PATHWAY_DB_ID = 1643685L;
	// Ends each value in a cache key, so that e.g. values "12","3" and "1","23" do not produce the same key.
	private static final String CACHE_KEY_SEPARATOR = "|";

	private ConfigProperties configProperties;
	private String targetSpeciesCode;
	private StableIdentifierGenerator stableIdentifierGenerator;
	private CuratorToolAPI curatorToolAPI;

	// The ReferenceDatabase a cross-reference to another Reactome event refers to.
	static final String REACTOME_REFERENCE_DATABASE_NAME = "Reactome";
	// The url and accessUrl given to the Reactome ReferenceDatabase when it has to be created. ###ID### is replaced by
	// the stable identifier of the event referred to.
	static final String REACTOME_URL = "https://reactome.org";
	static final String REACTOME_ACCESS_URL = "https://reactome.org/content/detail/###ID###";

	private SimpleInstance evidenceType;
	private SimpleInstance summation;
	private SimpleInstance reactomeReferenceDatabase;

	private SimpleInstance speciesInst;
	private Map<String,SimpleInstance> mockedIdenticals = new HashMap<>();
	// The TopLevelPathway dbIds above each event, by the event's dbId. Every reaction's check climbs the same human
	// hasEvent hierarchy, and the run never changes that hierarchy -- it only adds inferred events to inferred
	// pathways -- so each event's are worked out once.
	private final Map<Long, Set<Long>> eventDbIdToTopLevelPathwayDbIds = new HashMap<>();
	// The human Pathways that have each event in their hasEvent, as shells, by the event's dbId; built on first use
	// by getParentPathways.
	private Map<Long, List<SimpleInstance>> eventDbIdToParentPathways;

	public InstanceUtilities(
		ConfigProperties configProperties,
		@Qualifier("targetSpeciesCode") String targetSpeciesCode,
		StableIdentifierGenerator stableIdentifierGenerator,
		CuratorToolAPI curatorToolAPI
	) {
		this.configProperties = configProperties;
		this.targetSpeciesCode = targetSpeciesCode;
		this.stableIdentifierGenerator = stableIdentifierGenerator;
		this.curatorToolAPI = curatorToolAPI;
	}

//	@Bean(name = "instanceEditInst")
//	public GKInstance getInstanceEdit() throws Exception {
//		if (instanceEdit == null) {
//			instanceEdit = InstanceEditUtils.createInstanceEdit(
//				getCurrentDBA(), getPersonId(), "org.reactome.orthoinference");
//		}
//		return instanceEdit;
//	}

	// Find the instance specific to this species
	@Bean(name = "speciesInst")
	public SimpleInstance getSpeciesInstance() throws Exception {
		if (speciesInst == null) {
			speciesInst = new SimpleInstance();
			speciesInst.setSchemaClassName(ReactomeJavaConstants.Species);
			speciesInst.setDefaultPersonId(getCuratorToolAPI().getPersonId());
			speciesInst.setAttribute(ReactomeJavaConstants.name, getSpeciesName());
			speciesInst.setDisplayName(getSpeciesName());
			speciesInst = checkForIdenticalInstances(speciesInst, null);
		}
		return speciesInst;
	}

	// Creates new instance that will be inferred based on the incoming instances class
	public SimpleInstance createNewInferredGKInstance(SimpleInstance instanceToBeInferred) throws Exception {
		String reactionClass = instanceToBeInferred.getSchemaClassName();
		if (reactionClass.matches(ReactomeJavaConstants.ReferenceIsoform)) {
			reactionClass = ReactomeJavaConstants.ReferenceGeneProduct;
		}
		SimpleInstance inferredInst = new SimpleInstance();
		inferredInst.setSchemaClassName(reactionClass);

		if (instanceToBeInferred.getAttribute(ReactomeJavaConstants.compartment) != null) {
			inferredInst.setAttribute(ReactomeJavaConstants.compartment, getCompartments(instanceToBeInferred));
		}
		if (instanceToBeInferred.getAttribute(ReactomeJavaConstants.species) != null) {
			inferredInst.setAttribute(ReactomeJavaConstants.species, speciesInst);
		}
		return inferredInst;
	}
	
	// Some 'Compartment' instances were actually 'GO_CellularComponent' instances. This meant that the instances that
	// were pulled from the original instance's Compartment attribute could not be added to the new instance, due to
	// them being a GO_CellularComponent. This function is the workaround, producing a Compartment instance that
	// contains all the same attribute values.
	public SimpleInstance createCompartmentInstance(SimpleInstance compartmentInst) throws Exception {
		logger.warn(compartmentInst + " is a " + compartmentInst.getSchemaClassName() + " instead of a Compartment" +
			" -- creating new Compartment instance");
		SimpleInstance newCompartmentInst = new SimpleInstance();
		newCompartmentInst.setSchemaClassName(ReactomeJavaConstants.Compartment);
		newCompartmentInst.setDisplayName(compartmentInst.getDisplayName());
		// Only attributes that Compartment also has are copied. The dbId is left unset so the new instance is treated
		// as new when it is committed, and the display name, like the dbId, is held outside the attributes map.
		for (String attributeName : getCuratorToolAPI().getAttributeNames(ReactomeJavaConstants.Compartment)) {
			if (attributeName.equals("dbId") || attributeName.equals("displayName")) {
				continue;
			}
			Object attributeValue = compartmentInst.getAttribute(attributeName);
			if (attributeValue != null) {
				// A multi-valued attribute's list is copied so the two instances do not share it.
				newCompartmentInst.setAttribute(attributeName,
					attributeValue instanceof List ? new ArrayList<>((List<?>) attributeValue) : attributeValue);
			}
		}
		return checkForIdenticalInstances(newCompartmentInst, null);
	}

	// Equivalent to create_ghost from Perl; Returns a mock homologue that is needed in cases where an inference is
	// rejected, but the component isn't essential for the inference to be completed.
	public SimpleInstance createMockGKInstance(SimpleInstance instanceToBeMocked) throws Exception {
		SimpleInstance mockedInst = new SimpleInstance();
		mockedInst.setSchemaClassName(ReactomeJavaConstants.GenomeEncodedEntity);
		mockedInst.setDefaultPersonId(getCuratorToolAPI().getPersonId());
		mockedInst.setDisplayName("Ghost homologue of " + instanceToBeMocked.getDisplayName());

		// A shell (dbId, displayName and schemaClass only) has no name or compartment to copy, so one is inflated
		// first. Only the copied values come from the inflated instance; the instance itself is still the one used.
		SimpleInstance sourceInst = instanceToBeMocked;
		if (sourceInst.getAttributes() == null && sourceInst.getDbId() != null && sourceInst.getDbId() > 0) {
			SimpleInstance inflatedInst = getCuratorToolAPI().inflate(sourceInst);
			if (inflatedInst != null) {
				sourceInst = inflatedInst;
			}
		}

		// name is multi-valued, so its value is a list; the first name is the one the ghost is named after.
		String mockedInstName = CuratorToolAPI.getFirstAttributeValueAsString(sourceInst, ReactomeJavaConstants.name);
		mockedInst.setAttribute(ReactomeJavaConstants.name, "Ghost homologue of " + mockedInstName);
		mockedInst.setAttribute(ReactomeJavaConstants.inferredFrom, instanceToBeMocked);
		mockedInst.setAttribute(ReactomeJavaConstants.species, speciesInst);
		mockedInst.setAttribute(ReactomeJavaConstants.compartment,
			sourceInst.getAttribute(ReactomeJavaConstants.compartment));

		// Caching based on an instance's defining attributes. This reduces the number of 'checkForIdenticalInstance'
		// calls, which is slow.
		String cacheKey = getCacheKey(mockedInst);
		if (mockedIdenticals.get(cacheKey) != null) {
			mockedInst = mockedIdenticals.get(cacheKey);
		} else {
			mockedInst = checkForIdenticalInstances(mockedInst, instanceToBeMocked);
			mockedIdenticals.put(cacheKey, mockedInst);
		}
		addInferredToValue(instanceToBeMocked, mockedInst);

		return mockedInst;
	}

	// Checks that equivalent instances don't already exist in the DB, substituting if they do
	public SimpleInstance checkForIdenticalInstances(SimpleInstance inferredInst, SimpleInstance originalInst)
		throws Exception {
		// An instance with a positive dbId is already stored -- e.g. the single inferred member that
		// createInfEntitySet substitutes for its EntitySet -- so it is its own identical instance. curator-tool-ws
		// does not always match an instance to itself, and committing it again here would send a copy whose
		// "modified" InstanceEdit is stale (later commits went through refreshed copies), which curator-tool-ws
		// rejects with an InstanceChangedException.
		if (inferredInst.getDbId() != null && inferredInst.getDbId() > 0) {
			return inferredInst;
		}
		SimpleInstance identicalInst = findIdenticalInstance(inferredInst);
		if (identicalInst != null) {
			return identicalInst;
		}
		return storeNewInstance(inferredInst, originalInst);
	}

	/**
	 * Returns the stored instance identical to the inferred instance -- one whose defining attributes match -- or
	 * null if there is none.
	 *
	 * @param inferredInst - the inferred instance, not stored yet.
	 * @return the identical stored instance, or null.
	 */
	public SimpleInstance findIdenticalInstance(SimpleInstance inferredInst) {
		List<SimpleInstance> identicalInstances = getCuratorToolAPI().fetchIdenticalInstances(inferredInst);
		// The match includes subclasses -- e.g. a search for a ReferenceGeneProduct also finds a ReferenceIsoform
		// with the same identifier -- and comes back in no particular order, as MySQLAdaptor's did. An instance of
		// exactly the inferred instance's class is preferred, then the lowest dbId, so the choice is deterministic.
		return identicalInstances.stream()
			.min(Comparator.comparing((SimpleInstance identical) ->
					!identical.getSchemaClassName().equals(inferredInst.getSchemaClassName()))
				.thenComparing(SimpleInstance::getDbId, Comparator.nullsLast(Comparator.naturalOrder())))
			.orElse(null);
	}

	/**
	 * Stores an inferred instance that findIdenticalInstance found no identical instance for, giving a
	 * PhysicalEntity its stable identifier first.
	 *
	 * @param inferredInst - the inferred instance, not stored yet.
	 * @param originalInst - the instance it was inferred from, or null; used for a PhysicalEntity's stable identifier.
	 * @return inferredInst, with the dbId the database assigned.
	 */
	public SimpleInstance storeNewInstance(SimpleInstance inferredInst, SimpleInstance originalInst) throws Exception {
		if (isPhysicalEntity(inferredInst)) {
			SimpleInstance orthoStableIdentifierInst = stableIdentifierGenerator
				.generateOrthologousStableId(inferredInst, originalInst);
			// Null when inferredInst already has a stable identifier, which is then left as it is.
			if (orthoStableIdentifierInst != null) {
				inferredInst.setAttribute(ReactomeJavaConstants.stableIdentifier, orthoStableIdentifierInst);
			}
		}
		// Commit copies the dbId the database assigns back onto inferredInst.
		getCuratorToolAPI().commit(inferredInst);
		return inferredInst;
	}

	private boolean isPhysicalEntity(SimpleInstance instance) {
		return PhysicalEntity.class.isAssignableFrom(instance.getGraphModelClass());
	}

	// Adds the inferred instance to the source instance's inferredTo attribute and commits the source instance.
	public void addInferredToValue(SimpleInstance sourceInst, SimpleInstance inferredInst) {
		addAttributeValueAndCommit(sourceInst, inferredInst, ReactomeJavaConstants.inferredTo);
	}

	// Adds the source instance to the inferred instance's inferredFrom attribute and commits the inferred instance.
	public void addInferredFromValue(SimpleInstance inferredInst, SimpleInstance sourceInst) {
		addAttributeValueAndCommit(inferredInst, sourceInst, ReactomeJavaConstants.inferredFrom);
	}

	/**
	 * Adds a cross-reference to the referenced event onto the instance and commits the instance: a DatabaseIdentifier
	 * of the "Reactome" ReferenceDatabase whose identifier is the referenced event's stable identifier. The
	 * ReferenceDatabase is created the first time if there is none. An identical DatabaseIdentifier already stored is
	 * used rather than a new one, and nothing is committed if the instance already holds it.
	 *
	 * @param instance - the instance given the cross-reference, e.g. the reaction inferred for the species.
	 * @param referencedEvent - the event it refers to, e.g. a reaction curated by hand for the species from the same
	 * human reaction. Nothing is added if it has no stable identifier.
	 */
	public void addReactomeCrossReference(SimpleInstance instance, SimpleInstance referencedEvent) throws Exception {
		SimpleInstance stableIdentifierInst =
			(SimpleInstance) referencedEvent.getAttribute(ReactomeJavaConstants.stableIdentifier);
		if (stableIdentifierInst == null) {
			logger.warn(referencedEvent + " has no stable identifier -- not adding it as a cross-reference to " +
				instance);
			return;
		}
		String identifier = stableIdentifierGenerator.getIdentifier(stableIdentifierInst);

		SimpleInstance databaseIdentifier = new SimpleInstance();
		databaseIdentifier.setSchemaClassName(ReactomeJavaConstants.DatabaseIdentifier);
		databaseIdentifier.setDefaultPersonId(getCuratorToolAPI().getPersonId());
		databaseIdentifier.setAttribute(ReactomeJavaConstants.identifier, identifier);
		databaseIdentifier.setAttribute(ReactomeJavaConstants.referenceDatabase, getReactomeReferenceDatabase());
		databaseIdentifier.setDisplayName(REACTOME_REFERENCE_DATABASE_NAME + ":" + identifier);
		databaseIdentifier = checkForIdenticalInstances(databaseIdentifier, null);

		logger.info("Adding cross-reference " + databaseIdentifier + " to " + instance);
		addAttributeValueAndCommit(instance, databaseIdentifier, ReactomeJavaConstants.crossReference);
	}

	// Looked up on the first cross-reference, and created then if there is none, so that it exists only in a
	// database that holds such a cross-reference.
	private SimpleInstance getReactomeReferenceDatabase() {
		if (reactomeReferenceDatabase == null) {
			reactomeReferenceDatabase = getCuratorToolAPI().fetchReferenceDatabase(REACTOME_REFERENCE_DATABASE_NAME);
			if (reactomeReferenceDatabase == null) {
				reactomeReferenceDatabase = createReactomeReferenceDatabase();
			}
		}
		return reactomeReferenceDatabase;
	}

	private SimpleInstance createReactomeReferenceDatabase() {
		logger.info("No ReferenceDatabase named " + REACTOME_REFERENCE_DATABASE_NAME + " -- creating one");
		SimpleInstance referenceDatabase = new SimpleInstance();
		referenceDatabase.setSchemaClassName(ReactomeJavaConstants.ReferenceDatabase);
		referenceDatabase.setDefaultPersonId(getCuratorToolAPI().getPersonId());
		referenceDatabase.setAttribute(ReactomeJavaConstants.name,
			new ArrayList<>(Collections.singletonList(REACTOME_REFERENCE_DATABASE_NAME)));
		referenceDatabase.setAttribute(ReactomeJavaConstants.url, REACTOME_URL);
		referenceDatabase.setAttribute(ReactomeJavaConstants.accessUrl, REACTOME_ACCESS_URL);
		referenceDatabase.setDisplayName(REACTOME_REFERENCE_DATABASE_NAME);
		// Commit copies the dbId the database assigns back onto the instance.
		getCuratorToolAPI().commit(referenceDatabase);
		return referenceDatabase;
	}

	// Adds the source instance to the inferredFrom attribute of an inferred instance that is not stored yet, without
	// committing, so that the value is stored by the instance's first commit rather than by a second one.
	// An instance that is already stored is left alone: a value set only in memory on it would make
	// addInferredFromValue find the value present and skip the commit, so it would never be stored.
	public void addInferredFromValueBeforeStoring(SimpleInstance inferredInst, SimpleInstance sourceInst) {
		if (inferredInst.getDbId() != null && inferredInst.getDbId() > 0) {
			return;
		}
		addAttributeValueIfNecessary(inferredInst, sourceInst, ReactomeJavaConstants.inferredFrom);
	}

	/**
	 * Adds the inferred instance to the source instance's inferredTo (PhysicalEntity, Regulation) or orthologousEvent
	 * (Event) attribute WITHOUT committing the source instance. Only for an inferred instance that is already stored
	 * with the source in its inferredFrom.
	 *
	 * In the graph model, the inferred instance's inferredFrom and the source's inferredTo/orthologousEvent are the
	 * same "inferredTo" relationship, seen from opposite ends, so storing the inferred instance's inferredFrom has
	 * already stored this value. Committing the source as well would change nothing, but would cost a full rewrite
	 * of every one of the source's relationships. The value is still added to the caller's copy so that the copy
	 * agrees with the database. Should the copy be committed later, curator-tool-ws never clears these two
	 * attributes before a commit and merges their edges rather than duplicating them, so the copy is safe to commit.
	 *
	 * @param sourceInst - the (human) instance the inferred instance was inferred from.
	 * @param inferredInst - the stored inferred instance, whose inferredFrom holds sourceInst.
	 * @param attribute - inferredTo or orthologousEvent.
	 */
	public void addValueStoredByInferredFrom(SimpleInstance sourceInst, SimpleInstance inferredInst, String attribute) {
		addAttributeValueIfNecessary(sourceInst, inferredInst, attribute);
	}

	// An attribute is valid if the graph model class for the instance's schema class has a getter for it
	public boolean isValidAttribute(SimpleInstance instance, String attributeName) {
		Class<?> graphModelClass = instance.getGraphModelClass();
		return graphModelClass != null &&
			ReflectionUtils.findMethod(graphModelClass, "get" + StringUtils.capitalize(attributeName)) != null;
	}

	// An attribute is multi-valued if the graph model class for the instance's schema class has a getter for it that
	// returns a Collection. The same attribute can differ between classes: psiMod is a List on a ReplacedResidue but
	// a single PsiMod on a TranslationalModification.
	public boolean isMultiValuedAttribute(SimpleInstance instance, String attributeName) {
		Class<?> graphModelClass = instance.getGraphModelClass();
		if (graphModelClass == null) {
			return false;
		}
		Method getter =
			ReflectionUtils.findMethod(graphModelClass, "get" + StringUtils.capitalize(attributeName));
		return getter != null && Collection.class.isAssignableFrom(getter.getReturnType());
	}

	// True if the entity's schema class is schemaClassType or any subclass of it. The graph model classes mirror the
	// graph database's schema hierarchy, so class assignability is equivalent to 'isa' on the schema class.
	public boolean isSchemaClassType(SimpleInstance entity, String schemaClassType) {
		Class<? extends DatabaseObject> entityClass = entity.getGraphModelClass();
		if (entityClass == null) {
			return false;
		}

		try {
			Class<?> schemaClass = Class.forName(DatabaseObject.class.getPackageName() + "." + schemaClassType);
			return schemaClass.isAssignableFrom(entityClass);
		} catch (ClassNotFoundException e) {
			throw new IllegalArgumentException("Unknown schema class: " + schemaClassType, e);
		}
	}

	// A commit replaces every attribute of the stored instance, so the value is added to an up-to-date copy: if this
	// run has already committed the instance, the copy the caller holds is stale and committing it would be rejected
	// or write its old values back over the stored ones. The caller's copy is left as it is.
	private void addAttributeValueAndCommit(SimpleInstance instance, SimpleInstance value, String attribute) {
		SimpleInstance currentInstance = getCuratorToolAPI().refresh(instance);
		// Null when this run has deleted the instance, and committing it would re-create it.
		if (currentInstance == null) {
			logger.warn(instance + " has been deleted -- not adding " + value + " to its " + attribute);
			return;
		}
		// Committing an unchanged instance would cost a full write and change nothing.
		if (hasAttributeValue(currentInstance, value, attribute)) {
			return;
		}
		addAttributeValueIfNecessary(currentInstance, value, attribute);
		getCuratorToolAPI().commit(currentInstance);
	}

	// True if the attribute already holds an instance with the value's dbId. A SimpleInstance holds an unset attribute
	// as null and a single value as itself rather than in a List; getAttributeValues handles both.
	private boolean hasAttributeValue(SimpleInstance instance, SimpleInstance value, String attribute) {
		Long valueDbId = value.getDbId();
		for (SimpleInstance attributeValue : getAttributeValues(instance, attribute)) {
			if (attributeValue.getDbId() != null && attributeValue.getDbId().equals(valueDbId)) {
				return true;
			}
		}
		return false;
	}

	// Returns a shell of the instance -- dbId, displayName and schemaClass, with no attributes -- which is all
	// curator-tool-ws needs to link to an instance that is already stored. An instance that is not stored yet is
	// returned as it is, since a commit needs its attributes to create it.
	private SimpleInstance createReference(SimpleInstance instance) {
		if (instance.getDbId() == null || instance.getDbId() < 0) {
			return instance;
		}
		SimpleInstance reference = new SimpleInstance();
		reference.setDbId(instance.getDbId());
		reference.setDisplayName(instance.getDisplayName());
		reference.setSchemaClassName(instance.getSchemaClassName());
		return reference;
	}

	// Checks if the instanceToCheck already contains the instanceToUse in the multi-value attribute
	@SuppressWarnings("unchecked")
	public SimpleInstance addAttributeValueIfNecessary(SimpleInstance instanceToBeCheckedForExistingAttribute,
														  SimpleInstance instanceContainingAttributeToBeChecked,
														  String attribute) {
		// Original version of this function had two checks: For 'multivalue attribute' and for 'instance-type object'. 
		// Now we know the only attributes being passed through here are inferredTo, inferredFrom, orthologousEvent,
		// and hasEvent, which are all multivalue attribute classes.
		// We also know that it will always be a GKInstance passed through here (see arguments), so we are able to
		// forego both checks.
		if (!hasAttributeValue(
			instanceToBeCheckedForExistingAttribute, instanceContainingAttributeToBeChecked, attribute)) {
			// The existing values are copied into a new List, which leaves the instance's own List unchanged until
			// it is set.
			List<SimpleInstance> attributeInstancesFromInferredInstance =
				getAttributeValues(instanceToBeCheckedForExistingAttribute, attribute);
			// Only a reference (dbId, displayName and schemaClass) is added, not the instance itself. The two
			// instances are often linked both ways (inferredFrom/inferredTo), and if each held the other with all its
			// attributes, committing either would hand curator-tool-ws a cycle that it walks until the stack overflows.
			attributeInstancesFromInferredInstance.add(createReference(instanceContainingAttributeToBeChecked));
			instanceToBeCheckedForExistingAttribute.setAttribute(attribute, attributeInstancesFromInferredInstance);
		}
		return instanceToBeCheckedForExistingAttribute;
	}
	
	// Returns the instance values of a multi-valued attribute as a new List. A SimpleInstance holds an unset attribute
	// as null and a single value as itself rather than in a List, so neither can be cast to a Collection.
	@SuppressWarnings("unchecked")
	public List<SimpleInstance> getAttributeValues(SimpleInstance instance, String attribute) {
		Object value = instance.getAttribute(attribute);
		if (value instanceof List) {
			return new ArrayList<>((List<SimpleInstance>) value);
		}
		return value != null ? new ArrayList<>(Collections.singletonList((SimpleInstance) value)) : new ArrayList<>();
	}

	// Caching. This function goes through each defining attribute of the incoming instance and produces a string of
	// the attribute values (DB IDs if the attribute is an instance).
	// This allows for identical instances held in memory to be used before trying to use fetchIdenticalInstances,
	// which is expensive.
	// The key starts with the schema class and names each attribute before its values. Without them, instances of
	// different classes sharing a cache could collide -- e.g. a DefinedSet with members A and B, and a CandidateSet
	// with candidate A and member B, would both have the key "A|B|null|", and one would be used for the other.
	public String getCacheKey(SimpleInstance inferredInst) {
		StringBuilder key = new StringBuilder(inferredInst.getSchemaClassName()).append(CACHE_KEY_SEPARATOR);
		for (String definingAttrName : getCuratorToolAPI().getDefiningAttributeNames(inferredInst.getSchemaClassName())) {
			key.append(definingAttrName).append("=");
			Object attributeValue = inferredInst.getAttribute(definingAttrName);
			// A SimpleInstance holds a multi-valued attribute's values as a List and a single value as itself.
			if (attributeValue instanceof List) {
				List<?> multiValueAttributes = (List<?>) attributeValue;
				if (multiValueAttributes.isEmpty()) {
					key.append("null").append(CACHE_KEY_SEPARATOR);
				}
				for (Object attribute : multiValueAttributes) {
					key.append(getCacheKeyValue(attribute)).append(CACHE_KEY_SEPARATOR);
				}
			} else if (attributeValue != null) {
				key.append(getCacheKeyValue(attributeValue)).append(CACHE_KEY_SEPARATOR);
			} else {
				key.append("null").append(CACHE_KEY_SEPARATOR);
			}
		}
		return key.toString();
	}

	// Instance values are represented by their DB IDs, all others by their own value.
	private String getCacheKeyValue(Object attributeValue) {
		if (attributeValue instanceof SimpleInstance) {
			return String.valueOf(((SimpleInstance) attributeValue).getDbId());
		}
		return String.valueOf(attributeValue);
	}

	/**
	 * This method returns true if the only parent Pathway of the incoming Event instance is Disease.
	 * Instances with only Disease as a parent will not be inferred. Those that are a member of Disease AND
	 * another Pathway will be inferred, but the Disease Pathway (and sub-Pathway) inference will be skipped.
	 * @param eventInst -- GKInstance that will be checked for parent Pathways.
	 * @return boolean -- true if only parent is Disease Pathway, false if not.
	 * @throws Exception -- Thrown by MySQLAdaptor.
	 */
	public boolean onlyInDiseasePathway(SimpleInstance eventInst) throws Exception {
		Set<Long> topLevelPathwayDbIds = getTopLevelPathwayDbIds(eventInst);
		return topLevelPathwayDbIds.size() == 1 && topLevelPathwayDbIds.contains(DISEASE_PATHWAY_DB_ID);
	}

	/**
	 * Finds all 'hasEvent' referrals for the incoming Pathway instance. If there aren't any referrals via that
	 * attribute, then it is considered a TopLevelPathway. TopLevelPathway DbIds are added to a Set and returned.
	 * This method checks all Pathway referrals recursively up the Pathway hierarchy.
	 * @param pathway -- GKInstance that will be checked for 'hasEvent' referrals.
	 * @return -- Set<GKInstance> containing a list of all TopLevelPathway DbIds for incoming Event instance.
	 * @throws Exception -- Thrown by MySQLAdaptor.
	 */
	private Set<Long> getTopLevelPathwayDbIds(SimpleInstance pathway) throws Exception {
		Set<Long> cachedTopLevelPathwayDbIds = eventDbIdToTopLevelPathwayDbIds.get(pathway.getDbId());
		if (cachedTopLevelPathwayDbIds != null) {
			return cachedTopLevelPathwayDbIds;
		}
		Set<Long> topLevelPathwayDbIds = Collections.unmodifiableSet(findTopLevelPathwayDbIds(pathway));
		eventDbIdToTopLevelPathwayDbIds.put(pathway.getDbId(), topLevelPathwayDbIds);
		return topLevelPathwayDbIds;
	}

	private Set<Long> findTopLevelPathwayDbIds(SimpleInstance pathway) throws Exception {
		List<SimpleInstance> parentPathways = getParentPathways(pathway);
		if (parentPathways.isEmpty()) {
			return new HashSet<>(Arrays.asList(pathway.getDbId()));
		}

		Set<Long> topLevelPathwayDbIds = new HashSet<>();
		for (SimpleInstance parentPathway : parentPathways) {
			topLevelPathwayDbIds.addAll(getTopLevelPathwayDbIds(parentPathway));
		}

		return topLevelPathwayDbIds;
	}

	/**
	 * Returns the human Pathways whose hasEvent holds the event, as shells -- dbId, displayName and schemaClass only
	 * -- in ascending dbId order, or an empty list if there are none (a TopLevelPathway, or an event in no Pathway).
	 *
	 * <p>
	 * Asking curator-tool-ws for an event's referrers costs a call each time, and the run asks for the parents of
	 * every human reaction and every Pathway above it (about 70k calls, 17 minutes of a mouse run). Instead every
	 * human Pathway is read once, on first use, and the hasEvent values are turned round into a map from each
	 * event to the Pathways that hold it. The run never changes a human Pathway's hasEvent, so the map stays
	 * correct. Only Pathways whose species is Homo sapiens are read: a human event is only ever in human Pathways.
	 *
	 * @param event - a human Event.
	 * @return the Pathways that have the event in their hasEvent.
	 */
	public List<SimpleInstance> getParentPathways(SimpleInstance event) {
		if (eventDbIdToParentPathways == null) {
			eventDbIdToParentPathways = buildEventDbIdToParentPathways();
		}
		return eventDbIdToParentPathways.getOrDefault(event.getDbId(), Collections.emptyList());
	}

	private Map<Long, List<SimpleInstance>> buildEventDbIdToParentPathways() {
		List<SimpleInstance> humanPathwayShells =
			getCuratorToolAPI().fetchInstancesBySpecies(ReactomeJavaConstants.Pathway, "Homo sapiens");
		// curator-tool-ws reports a failed search as an empty result rather than an error, so nothing found may
		// mean the search failed -- every reaction would then look like a TopLevelPathway of its own, and no
		// Pathway would be inferred.
		if (humanPathwayShells.isEmpty()) {
			logger.warn("Could not find any Homo sapiens Pathway instances -- no event will have a parent Pathway");
		}

		Map<Long, List<SimpleInstance>> parentPathwaysByEventDbId = new HashMap<>();
		for (SimpleInstance pathwayShell : humanPathwayShells) {
			SimpleInstance pathway = getCuratorToolAPI().inflate(pathwayShell);
			if (pathway == null) {
				throw new IllegalStateException("No Pathway found for db id " + pathwayShell.getDbId() +
					" (" + pathwayShell.getDisplayName() + ") returned by the human Pathway search");
			}
			SimpleInstance pathwayReference = createReference(pathway);
			for (SimpleInstance childEvent : getAttributeValues(pathway, ReactomeJavaConstants.hasEvent)) {
				List<SimpleInstance> parentPathways =
					parentPathwaysByEventDbId.computeIfAbsent(childEvent.getDbId(), dbId -> new ArrayList<>());
				// A Pathway listing the same event twice is still one parent.
				if (parentPathways.stream().noneMatch(parent -> parent.getDbId().equals(pathway.getDbId()))) {
					parentPathways.add(pathwayReference);
				}
			}
		}
		parentPathwaysByEventDbId.values()
			.forEach(parentPathways -> parentPathways.sort(Comparator.comparing(SimpleInstance::getDbId)));
		logger.info("Read the hasEvent of " + humanPathwayShells.size() + " Homo sapiens Pathways");
		return parentPathwaysByEventDbId;
	}

	public SimpleInstance getEvidenceType() throws Exception {
		if (evidenceType == null) {
			String evidenceTypeText = "inferred by electronic annotation";

			evidenceType = new SimpleInstance();
			evidenceType.setSchemaClassName(ReactomeJavaConstants.EvidenceType);
			evidenceType.setDefaultPersonId(getCuratorToolAPI().getPersonId());
			evidenceType.setAttribute(ReactomeJavaConstants.name, Arrays.asList(evidenceTypeText, "IEA"));
			evidenceType.setDisplayName(evidenceTypeText);
			evidenceType = checkForIdenticalInstances(evidenceType, null);
		}
		return evidenceType;
	}

	public SimpleInstance getSummationInstance() throws Exception {
		if (summation == null) {
			summation = new SimpleInstance();
			summation.setSchemaClassName(ReactomeJavaConstants.Summation);
			summation.setDefaultPersonId(getCuratorToolAPI().getPersonId());
			String summationText = "This event has been computationally inferred from an event that has been" +
				" demonstrated in another species.<p>The inference is based on the homology mapping from PANTHER." +
				" Briefly, reactions for which all involved PhysicalEntities (in input, output and catalyst) have a" +
				" mapped orthologue/paralogue (for complexes at least 75% of components must have a mapping) are" +
				" inferred to the other species. High level events are also inferred for these events to allow for" +
				" easier navigation.<p><a href='/electronic_inference_compara.html' target = 'NEW'>More details and" +
				" caveats of the event inference in Reactome.</a> For details on PANTHER see also:" +
				" <a href='https://www.pantherdb.org/about.jsp' target='NEW'>https://www.pantherdb.org/about.jsp</a>";
			summation.setAttribute(ReactomeJavaConstants.text, summationText);
			summation.setDisplayName(summationText);
			summation = checkForIdenticalInstances(summation, null);
		}
		return summation;
	}

	public List<SimpleInstance> getCompartments(SimpleInstance instanceToBeInferred) throws Exception {
		List<SimpleInstance> compartments = new ArrayList<>();
		for (SimpleInstance compartmentInst : (List<SimpleInstance>) instanceToBeInferred.getAttribute(ReactomeJavaConstants.compartment)) {
			if (compartmentInst.getSchemaClassName().equals(ReactomeJavaConstants.Compartment)) {
				compartments.add(compartmentInst);
			} else {
				compartments.add(createCompartmentInstance(compartmentInst));
			}
		}
		return compartments;
	}

	// Returns the attribute's first value, inflated, or null if it has none. A SimpleInstance holds a single value as
	// itself and multiple values as a List; getAttributeValues handles both.
	public SimpleInstance getInflatedInstance(SimpleInstance instance, String attribute) {
		List<SimpleInstance> attributeValues = getAttributeValues(instance, attribute);
		return attributeValues.isEmpty() ? null : curatorToolAPI.inflate(attributeValues.get(0));
	}

	// Returns the stored instance with all its attributes, e.g. for a shell, or null if it is not stored.
	public SimpleInstance inflate(SimpleInstance instance) {
		return curatorToolAPI.inflate(instance);
	}

	// Returns the stored instances that hold the instance in the given attribute, as shells.
	public List<SimpleInstance> getReferrers(SimpleInstance instance, String referrerAttributeName) throws Exception {
		return curatorToolAPI.getReferrers(instance, referrerAttributeName);
	}

	// Returns the attribute's values, inflated. A SimpleInstance holds a single value (e.g. psiMod) as itself rather
	// than in a List, so the value cannot simply be cast to a Collection; getAttributeValues handles both.
	public List<SimpleInstance> getInflatedInstances(SimpleInstance instance, String attribute) {
		return getAttributeValues(instance, attribute).stream()
			.map(i -> curatorToolAPI.inflate(i)).collect(Collectors.toList());
	}

	private String getSpeciesName() throws IOException, ParseException {
		return this.configProperties.getSpeciesConfig().getSpeciesName(this.targetSpeciesCode);
	}

	private long getPersonId() {
		return this.configProperties.getPersonId();
	}

	private CuratorToolAPI getCuratorToolAPI() {
		return this.curatorToolAPI;
	}

	private static <E> List<E> safeList(Collection<E> collection) {
		return Optional.ofNullable(collection).map(InstanceUtilities::convertToList).orElse(Collections.emptyList());
	}

	private static <E> List<E> convertToList(Collection<E> collection) {
		return new ArrayList<>(collection);
	}
}
